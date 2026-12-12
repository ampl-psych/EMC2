#include "trend_mapping.hpp"
#include "kernels.h"
#include <EMC2/trend.hpp>
#include <set>
#include <numeric>

namespace {
using namespace Rcpp;
std::vector<std::string> strings(SEXP x) {
    return Rf_isNull(x) ? std::vector<std::string>{} : as<std::vector<std::string>>(x);
}
byom::MappingPhase phase(const std::string& x) {
    if (x == "premap") return byom::MappingPhase::Premap;
    if (x == "pretransform") return byom::MappingPhase::Pretransform;
    if (x == "posttransform") return byom::MappingPhase::Posttransform;
    stop("Unknown trend phase: %s", x);
}
std::string channel(const std::string& name, byom::MappingPhase stage) {
    if (name.find(':') != std::string::npos) return name;
    return stage == byom::MappingPhase::Premap ? "coefficient:" + name :
           stage == byom::MappingPhase::Pretransform ? "linear:" + name : name;
}
struct KernelPlan {
    KernelType type;
    int rows, parameters, slots, inputs;
    bool variadic, rowwise;
    emc_trend_kernel custom = nullptr;
    std::vector<int> selected, expand, reset, belief_reset, streams;
    std::vector<uint8_t> first;
    std::vector<uint8_t> active;
    KernelArgs args;
};
struct KernelWorkspace {
    std::vector<std::unique_ptr<BaseKernel>> kernels;
    std::vector<Mat> inputs;
    std::vector<SequentialKernel*> sequential;
    KernelParsView parameters;
    byom::Mat parameter_values, last;
    std::vector<int> one{0};
    std::vector<int> selected;
    byom::Mat custom_parameters, custom_inputs, custom_outputs;
    explicit KernelWorkspace(const KernelPlan& p) {
        selected = p.selected;
        parameters.n_rows = p.rows;
        parameters.cols.resize(p.parameters);
        parameter_values.resize(p.rows, p.parameters);
        last.resize(1, p.streams.size() * (p.variadic ? p.inputs : p.slots));
        if (p.custom) {
            custom_parameters.resize(p.selected.size(), p.parameters);
            custom_inputs.resize(p.selected.size(), p.inputs);
            custom_outputs.resize(p.selected.size(), 1);
            return;
        }
        for (int s = 0; s < p.slots; ++s) {
            kernels.push_back(make_kernel(p.type));
            kernels.back()->set_kernel_args(p.args);
            kernels.back()->prepare(p.rows, p.inputs);
            sequential.push_back(dynamic_cast<SequentialKernel*>(kernels.back().get()));
            inputs.emplace_back(p.rows, p.variadic ? p.inputs : 1);
        }
    }
};
std::vector<int> reset_column(const List& args, const char* name, const DataFrame& data) {
    if (!args.containsElementNamed(name) || Rf_isNull(args[name])) return {};
    std::string column = as<std::string>(args[name]);
    if (!data.containsElementNamed(column.c_str())) stop("Missing trend reset column: %s", column);
    IntegerVector values = as<IntegerVector>(data[column]);
    std::vector<int> result(values.begin(), values.end());
    for (int value : result) if (value == NA_INTEGER) stop("Trend reset flags cannot be missing");
    return result;
}
} // namespace

void append_trends(byom::MappingPlan& mapping, const Rcpp::List& trend, const Rcpp::DataFrame& data) {
    using namespace Rcpp;
    using byom::MappingOperation;
    const int n = data.nrows();
    List kernels = trend["kernels"], bases = trend["bases"];
    CharacterVector ids = kernels.names();
    auto add_data = [&](const std::string& name, SEXP values) {
        std::string label = "data:" + name;
        auto found = std::find(mapping.data_names.begin(), mapping.data_names.end(), label);
        if (found != mapping.data_names.end()) return label;
        NumericVector numbers = as<NumericVector>(values);
        if (numbers.size() != n) stop("Trend inputs must match observation rows");
        const int column = mapping.data_names.size();
        mapping.data_names.push_back(label);
        mapping.data.conservativeResize(n, column + 1);
        std::copy(numbers.begin(), numbers.end(), mapping.data.col(column).data());
        return label;
    };
    std::map<std::string, std::vector<std::string>> outputs;
    std::map<std::string, MappingOperation> prepared_kernels;
    for (int k = 0; k < kernels.size(); ++k) {
        const std::string id = as<std::string>(ids[k]);
        List kernel = kernels[k];
        auto plan = std::make_shared<KernelPlan>();
        plan->type = to_kernel_type(as<std::string>(kernel["type"]));
        if (plan->type == KernelType::Custom) {
            SEXP ptr = kernel["pointer"];
            if (TYPEOF(ptr) != EXTPTRSXP || !R_ExternalPtrAddr(ptr) ||
                R_ExternalPtrTag(ptr) != Rf_install("emc_native_trend")) stop("Invalid native custom kernel");
            plan->custom = *static_cast<emc_trend_kernel*>(R_ExternalPtrAddr(ptr));
        }
        auto parameters = strings(kernel["pnames"]), covariates = strings(kernel["cov_names"]),
             par_input = strings(kernel["par_input"]);
        plan->rows = n; plan->parameters = parameters.size();
        plan->inputs = covariates.size() + par_input.size();
        plan->variadic = plan->custom || plan->type == KernelType::RescorlaWagner;
        plan->slots = plan->variadic ? 1 : plan->inputs;
        if (!plan->inputs) stop("Trend kernel needs at least one input");
        byom::MappingPhase stage = byom::MappingPhase::Posttransform;
        std::set<int> streams;
        for (SEXP value : bases) {
            List base(value);
            if (as<std::string>(base["kernel_id"]) == id) {
                stage = std::min(stage, phase(as<std::string>(base["phase"])));
                streams.insert(as<int>(base["kernel_output"]));
            }
        }
        plan->streams.assign(streams.begin(), streams.end());
        std::string at = Rf_isNull(kernel["at"]) ? "" : as<std::string>(kernel["at"]);
        if (at == "lR" && !data.containsElementNamed("lR")) at.clear();
        bool push = as<std::string>(kernel["at_mode"]) == "push";
        std::vector<int> first(n, 1);
        if (!at.empty()) {
            if (!data.containsElementNamed(at.c_str()) || !Rf_inherits(data[at], "factor"))
                stop("Trend at must name a factor column: %s", at);
            IntegerVector levels = data[at];
            for (int r = 0; r < n; ++r) {
                if (levels[r] == NA_INTEGER) stop("Trend at factor cannot contain missing values");
                first[r] = levels[r] == 1;
            }
        }
        int previous = -1;
        for (int r = 0; r < n; ++r) {
            if (push || first[r]) { previous = plan->selected.size(); plan->selected.push_back(r); }
            plan->active.push_back(push || first[r]);
            if (previous < 0) stop("Trend rows must start with the first at level");
            plan->expand.push_back(previous);
            if (push) plan->first.push_back(first[r]);
        }
        List args = Rf_isNull(kernel["kernel_args"]) ? List() : as<List>(kernel["kernel_args"]);
        plan->reset = reset_column(args, "q_reset_column", data);
        plan->belief_reset = reset_column(args, "belief_reset_column", data);
        if (!plan->reset.empty()) plan->args.q_reset = plan->reset.data();
        if (!plan->belief_reset.empty()) plan->args.belief_reset = plan->belief_reset.data();
        if (push) plan->args.is_first_level_comp = plan->first.data();
        if (args.containsElementNamed("grid_res")) {
            plan->args.grid_res = as<int>(args["grid_res"]);
            if (plan->args.grid_res < 2) stop("grid_res must be at least two");
        }
        if (!plan->custom) {
            auto probe = make_kernel(plan->type);
            probe->set_kernel_args(plan->args);
            for (int stream : plan->streams)
                if (!probe->has_output_stream(stream)) stop("Unknown output stream for trend kernel %s", id);
        } else if (push) stop("Custom kernels use at = NULL or filter mode");
        MappingOperation op;
        op.name = "kernel:" + id; op.phase = stage;
        plan->rowwise = !as<bool>(kernel["sequential"]) && at.empty();
        op.rowwise = plan->rowwise;
        op.inputs = parameters;
        for (const auto& name : covariates) {
            if (!data.containsElementNamed(name.c_str())) stop("Missing trend covariate: %s", name);
            NumericVector values = as<NumericVector>(data[name]);
            if (!as<bool>(kernel["NA_allowed"]))
                for (double v : values) if (!std::isfinite(v)) stop("Trend covariate must be finite: %s", name);
            op.inputs.push_back(add_data(name, values));
        }
        for (const auto& name : par_input) op.inputs.push_back(channel(name, stage));
        const int width = plan->custom ? 1 : plan->variadic ? plan->inputs : plan->slots;
        for (int stream : plan->streams) for (int s = 0; s < width; ++s)
            op.outputs.push_back("kernel:" + id + ":" + std::to_string(stream) + ":" + std::to_string(s));
        outputs[id] = op.outputs;
        // Kernels retain their row indices and internal recurrence. Pure base
        // operations below still collapse duplicate inputs automatically.
        op.prepare = [plan] { return std::make_shared<KernelWorkspace>(*plan); };
        op.apply = [plan](const byom::Mat& in, Eigen::Ref<byom::Mat> out, void* storage) {
            auto& work = *static_cast<KernelWorkspace*>(storage);
            const int rows = in.rows();
            if (plan->rowwise) work.selected.resize(rows);
            if (plan->custom) {
                int count = work.selected.size();
                work.custom_parameters.resize(count, plan->parameters);
                work.custom_inputs.resize(count, plan->inputs);
                work.custom_outputs.resize(count, 1);
                for (int j = 0; j < plan->parameters; ++j) for (int r = 0; r < count; ++r)
                    work.custom_parameters(r,j) = in(work.selected[r], j);
                for (int j = 0; j < plan->inputs; ++j) for (int r = 0; r < count; ++r)
                    work.custom_inputs(r,j) = in(work.selected[r], plan->parameters+j);
                plan->custom(work.custom_parameters, work.custom_inputs, work.custom_outputs);
                for (int r = 0; r < rows; ++r) out(r,0) = work.custom_outputs(plan->rowwise ? r : plan->expand[r],0);
                return;
            }
            work.parameters.n_rows = rows;
            for (int p = 0; p < plan->parameters; ++p) work.parameters.cols[p] = in.col(p).data();
            for (int s = 0; s < plan->slots; ++s) {
                auto& input = work.inputs[s];
                input.nrow = rows;
                input.data.resize(rows * input.ncol);
                for (int j = 0; j < input.ncol; ++j)
                    std::copy_n(in.col(plan->parameters + (plan->variadic ? j : s)).data(), rows, input.colptr(j));
                auto& kernel = *work.kernels[s];
                kernel.run(work.parameters, input, work.selected);
                for (int j = 0; j < int(plan->streams.size()); ++j) {
                    KernelOutput values = kernel.get_output_stream(plan->streams[j]);
                    for (int col = 0; col < values.n_cols; ++col) {
                        const int destination = j * (plan->variadic ? plan->inputs : plan->slots) + (plan->variadic ? col : s);
                        for (int r = 0; r < rows; ++r) out(r, destination) = values(plan->rowwise ? r : plan->expand[r], col);
                    }
                }
            }
        };
        if (!plan->custom) {
            auto fill = [plan](const byom::Mat& in, KernelWorkspace& work, int r) {
                for (int j = 0; j < plan->parameters; ++j) {
                    work.parameter_values(r,j) = in(0,j);
                    work.parameters.cols[j] = work.parameter_values.col(j).data();
                }
                for (int s = 0; s < plan->slots; ++s)
                    for (int j = 0; j < work.inputs[s].ncol; ++j)
                        work.inputs[s](r,j) = in(0,plan->parameters + (plan->variadic ? j : s));
            };
            bool causal = true;
            const bool belief = plan->type == KernelType::BetaBinomial || plan->type == KernelType::BetaBinomialDecay ||
                plan->type == KernelType::BetaBinomialWindow || plan->type == KernelType::DBM || plan->type == KernelType::TPM;
            if (as<bool>(kernel["sequential"])) for (int stream : plan->streams)
                causal &= belief ? stream != 3 : plan->type == KernelType::Delta2Kernel ? stream <= 3 : stream == 1;
            if (causal) op.step = [plan, fill](const byom::Mat& in, Eigen::Ref<byom::Mat> out, void* storage, int r) {
                auto& work = *static_cast<KernelWorkspace*>(storage);
                if (plan->active[r]) {
                    fill(in,work,r); work.one[0] = r;
                    for (int s = 0; s < plan->slots; ++s) {
                        auto* sequential = work.sequential[s];
                        if (sequential) {
                            sequential->predict_row(work.parameters,r,work.inputs[s].ncol);
                            sequential->save_prediction(r);
                        }
                        else work.kernels[s]->run(work.parameters,work.inputs[s],work.one);
                        for (int j = 0; j < int(plan->streams.size()); ++j) {
                            KernelOutput values;
                            if (!sequential) values = work.kernels[s]->get_output_stream(plan->streams[j]);
                            int width = plan->variadic ? plan->inputs : 1;
                            for (int c = 0; c < width; ++c) {
                                int dest = j*(plan->variadic ? plan->inputs : plan->slots) + (plan->variadic ? c : s);
                                work.last(0,dest) = sequential ? sequential->current(plan->streams[j],c) : values(0,c);
                            }
                        }
                    }
                }
                out = work.last;
            };
            if (as<bool>(kernel["sequential"])) op.advance = [plan,fill](const byom::Mat& in, void* storage, int r) {
                if (!plan->active[r]) return;
                auto& work = *static_cast<KernelWorkspace*>(storage);
                fill(in,work,r);
                for (int s = 0; s < plan->slots; ++s)
                    if (work.sequential[s]) {
                        work.sequential[s]->restore_prediction(r);
                        work.sequential[s]->observe(work.parameters,work.inputs[s],r);
                    }
            };
            op.reset = [](void* storage) {
                auto& work = *static_cast<KernelWorkspace*>(storage);
                for (auto& kernel : work.kernels) kernel->reset();
            };
        }
        prepared_kernels.emplace(id, std::move(op));
    }
    for (int b = 0; b < bases.size(); ++b) {
        List base = bases[b];
        MappingOperation op;
        op.name = "base:" + std::to_string(b);
        op.phase = phase(as<std::string>(base["phase"]));
        std::string target = channel(as<std::string>(base["target_parameter"]), op.phase);
        const std::string type = as<std::string>(base["type"]), id = as<std::string>(base["kernel_id"]);
        bool weighted = type == "lin" || type == "centered";
        op.inputs = {target}; op.outputs = {target}; op.rowwise = true;
        auto parameters = strings(base["pnames"]);
        if (weighted) op.inputs.push_back(parameters.front());
        const std::string prefix = "kernel:" + id + ":" + std::to_string(as<int>(base["kernel_output"])) + ":";
        for (const auto& name : outputs[id]) if (name.compare(0, prefix.size(), prefix) == 0) op.inputs.push_back(name);
        const int count = op.inputs.size() - 1 - weighted;
        std::vector<int> coding;
        if (!Rf_isNull(base["coding"])) {
            std::vector<std::string> columns;
            const auto prefix = ".trend_coding_" + std::to_string(b + 1) + "_";
            for (const auto& name : strings(data.names()))
                if (name.compare(0, prefix.size(), prefix) == 0) columns.push_back(name);
            if (columns.size() != 1 && int(columns.size()) != count)
                stop("Trend coding must have one column or one per kernel input");
            for (int j = 0; j < count; ++j) {
                coding.push_back(op.inputs.size());
                op.inputs.push_back(add_data("coding:" + std::to_string(b) + ":" + std::to_string(j),
                                             data[columns[columns.size() == 1 ? 0 : j]]));
            }
        }
        op.apply = [weighted, count, coding, type](const byom::Mat& in, Eigen::Ref<byom::Mat> out, void*) {
            out.col(0) = in.col(0);
            for (int j = 0; j < count; ++j) for (int r = 0; r < in.rows(); ++r) {
                double value = in(r, 1 + weighted + j);
                if (type == "identity") out(r, 0) = value;
                else {
                    if (type == "centered") value -= .5;
                    if (weighted) value *= in(r, 1);
                    if (weighted && !coding.empty()) value *= in(r, coding[j]);
                    out(r, 0) += value;
                }
            }
        };
        auto kernel = prepared_kernels.find(id);
        if (kernel != prepared_kernels.end()) {
            mapping.operations.push_back(std::move(kernel->second));
            prepared_kernels.erase(kernel);
        }
        mapping.operations.push_back(std::move(op));
    }
}
