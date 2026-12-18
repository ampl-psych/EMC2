#include "trend_mapping.hpp"
#include <set>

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
    enum Action : uint8_t { Repeat, Run, Reset };
    emc2::KernelFactory create;
    int rows, parameters, inputs, slots, width;
    std::vector<int> streams;
    std::vector<uint8_t> first;
    std::vector<Action> action;
    emc2::KernelArgs args;
    int columns() const { return slots * width; }
    int offset(int slot) const { return parameters + slot * inputs; }
};

struct KernelWorkspace {
    std::vector<std::unique_ptr<emc2::Kernel>> kernels;
    std::vector<emc2::SequentialKernel*> learners;
    std::vector<double> pending;

    explicit KernelWorkspace(const KernelPlan& plan) {
        for (int s = 0; s < plan.slots; ++s) {
            auto k = plan.create();
            k->prepare(plan.args, plan.rows, plan.inputs);
            if (auto* learner = k->sequential()) learners.push_back(learner);
            kernels.push_back(std::move(k));
        }
        // Push mode predicts every accumulator before any of them sees feedback.
        if (plan.args.boundary && plan.args.rows_per_trial > 1)
            pending.resize(plan.args.rows_per_trial * plan.columns() * kernels.front()->streams());
    }

    double* saved(const KernelPlan& plan, int r, int slot) {
        return pending.data() + (r % plan.args.rows_per_trial * plan.slots + slot) * plan.width * kernels[slot]->streams();
    }

    void write(const KernelPlan& plan, Eigen::Ref<byom::Mat> out, int row, int slot) const {
        int col = slot * plan.width;
        for (int stream : plan.streams) {
            const double* values = kernels[slot]->output(stream);
            for (int c = 0; c < plan.width; ++c) out(row, col + c) = values[c];
            col += plan.columns();
        }
    }
};

void evaluate(emc2::Kernel& kernel, emc2::SequentialKernel* learner,
              KernelPlan::Action action, emc2::Row p, emc2::Row x) {
    if (action == KernelPlan::Reset) kernel.sequential()->reset(p);
    if (learner) learner->predict_row(p);
    else kernel.evaluate(p, x);
}

// A trial flag is repeated over accumulator rows. Only its first row restarts learning.
void mark_resets(KernelPlan& plan, SEXP reset, const DataFrame& data) {
    if (!plan.rows) return;
    plan.action.front() = KernelPlan::Reset;
    if (Rf_isNull(reset)) return;
    const std::string column = as<std::string>(reset);
    if (!data.containsElementNamed(column.c_str())) stop("Missing trend reset column: %s", column);
    SEXP flags = data[column];
    if (!Rf_isLogical(flags) && !Rf_isNumeric(flags)) stop("Use TRUE/FALSE or 0/1 for %s", column);
    NumericVector values = as<NumericVector>(flags);
    for (int r = 0; r < plan.rows; r += plan.args.rows_per_trial) {
        if (values[r] != 0 && values[r] != 1) stop("Use TRUE/FALSE or 0/1 for %s", column);
        for (int j = 1; j < plan.args.rows_per_trial; ++j)
            if (values[r+j] != values[r]) stop("%s must be constant within each trial", column);
        if (values[r] == 0) continue;
        if (plan.action[r] == KernelPlan::Repeat) stop("Block starts must match kernel updates. Use at = 'trial'.");
        plan.action[r] = KernelPlan::Reset;
    }
}
} // namespace

void append_trends(byom::MappingPlan& mapping, const Rcpp::List& trend, const Rcpp::DataFrame& data,
                   std::vector<TrendOutput>* record) {
    using namespace Rcpp;
    using byom::MappingOperation;
    const int n = data.nrows();
    const int block = as<int>(trend["rows_per_trial"]);
    const bool trial_boundaries = as<bool>(trend["trial_boundaries"]);
    if (record) mapping.output_names.clear();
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
    const SharedKernels* shared = trend.containsElementNamed("shared") ?
        XPtr<SharedKernels>(trend["shared"]).get() : nullptr;
    for (int k = 0; k < kernels.size(); ++k) {
        const std::string id = as<std::string>(ids[k]);
        List kernel = kernels[k];
        if (shared && as<bool>(kernel["sequential"])) {
            auto op = shared->at(id)(as<std::vector<int>>(trend["rows"]));
            outputs[id] = op.outputs;
            // The history uses the original coefficients, before any links.
            mapping.operations.insert(mapping.operations.begin(), std::move(op));
            continue;
        }
        auto plan = std::make_shared<KernelPlan>();
        const std::string type = as<std::string>(kernel["type"]);
        if (kernel.containsElementNamed("pointer")) {
            SEXP ptr = kernel["pointer"];
            if (TYPEOF(ptr) != EXTPTRSXP || !R_ExternalPtrAddr(ptr) ||
                R_ExternalPtrTag(ptr) != Rf_install("emc_kernel_factory")) stop("Invalid kernel factory");
            plan->create = *static_cast<emc2::KernelFactory*>(R_ExternalPtrAddr(ptr));
        } else plan->create = emc2::builtin_kernel(type);
        auto parameters = strings(kernel["pnames"]), covariates = strings(kernel["cov_names"]),
             par_input = strings(kernel["par_input"]);
        plan->rows = n; plan->args.rows_per_trial = block; plan->parameters = parameters.size();
        const int inputs = covariates.size() + par_input.size();
        if (!inputs) stop("Trend kernel needs at least one input");
        const bool joint = as<bool>(kernel["joint"]);
        plan->slots = joint ? 1 : inputs;
        plan->inputs = joint ? inputs : 1;
        auto probe = plan->create();
        plan->width = probe->width(plan->inputs);
        if (plan->width < 1) stop("A trend kernel needs at least one output column");
        byom::MappingPhase stage = byom::MappingPhase::Posttransform;
        std::set<int> streams;
        bool needs_input = false;
        for (SEXP value : bases) {
            List base(value);
            if (as<std::string>(base["kernel_id"]) == id) {
                stage = std::min(stage, phase(as<std::string>(base["phase"])));
                streams.insert(as<int>(base["kernel_output"]));
                needs_input |= as<bool>(base["needs_input"]);
            }
        }
        std::vector<int> selected;
        if (record && kernel.containsElementNamed("record")) {
            selected = as<std::vector<int>>(kernel["record"]);
            auto predictions = as<std::vector<int>>(kernel["predictions"]);
            for (int stream : selected) {
                streams.insert(stream);
                needs_input |= std::find(predictions.begin(), predictions.end(), stream) == predictions.end();
            }
        }
        plan->streams.assign(streams.begin(), streams.end());
        const bool sequential = probe->sequential() != nullptr;
        if (sequential != as<bool>(kernel["sequential"]) || probe->streams() != as<int>(kernel["n_outputs"]))
            stop("Kernel declaration and C++ implementation disagree for %s", type);
        const std::string at = Rf_isNull(kernel["at"]) ? "" : as<std::string>(kernel["at"]);
        const int stride = at == "trial" ? block : 1;
        const bool push = as<std::string>(kernel["at_mode"]) == "push";
        IntegerVector levels;
        if (!at.empty() && at != "trial") {
            if (!data.containsElementNamed(at.c_str()) || !Rf_inherits(data[at], "factor"))
                stop("Trend at must name a factor column: %s", at);
            levels = data[at];
            if (is_true(any(is_na(levels)))) stop("Trend at factor cannot contain missing values");
        }
        // Feedback arrives after all accumulators on the trial have been predicted.
        const bool check_boundary = trial_boundaries && sequential && block > 1 && at != "trial";
        plan->action.resize(n);
        bool all_rows = true;
        if (push) plan->first.resize(n);
        for (int r = 0; r < n; ++r) {
            const bool first = levels.size() ? levels[r] == 1 : r % stride == 0;
            if (check_boundary && first && r % block != 0)
                stop("Feedback requires kernel boundaries at trial starts. Use at = 'trial'.");
            if (push) plan->first[r] = first;
            plan->action[r] = push || first ? KernelPlan::Run : KernelPlan::Repeat;
            all_rows &= plan->action[r] != KernelPlan::Repeat;
        }
        if (n && plan->action.front() == KernelPlan::Repeat) stop("Trend rows must start with the first at level");
        if (sequential) mark_resets(*plan, kernel["reset"], data);
        List args = Rf_isNull(kernel["kernel_args"]) ? List() : as<List>(kernel["kernel_args"]);
        if (push) plan->args.boundary = plan->first.data();
        if (args.containsElementNamed("grid_res")) {
            plan->args.grid_res = as<int>(args["grid_res"]);
            if (plan->args.grid_res < 2) stop("grid_res must be at least two");
        }
        MappingOperation op;
        op.name = "kernel:" + id; op.phase = stage;
        op.rowwise = !sequential && all_rows;
        op.inputs = parameters;
        for (const auto& name : covariates) {
            if (!data.containsElementNamed(name.c_str())) stop("Missing trend covariate: %s", name);
            NumericVector values = as<NumericVector>(data[name]);
            if (!as<bool>(kernel["NA_allowed"]))
                for (double v : values) if (!std::isfinite(v)) stop("Trend covariate must be finite: %s", name);
            op.inputs.push_back(add_data(name, values));
        }
        for (const auto& name : par_input) op.inputs.push_back(channel(name, stage));
        for (int stream : plan->streams) for (int s = 0; s < plan->columns(); ++s)
            op.outputs.push_back("kernel:" + id + ":" + std::to_string(stream) + ":" + std::to_string(s));
        if (!selected.empty()) {
            for (int stream : selected) {
                auto it = std::find(plan->streams.begin(), plan->streams.end(), stream);
                auto first = op.outputs.begin() + (it - plan->streams.begin()) * plan->columns();
                mapping.output_names.insert(mapping.output_names.end(), first, first + plan->columns());
            }
            record->push_back({id, int(selected.size()), plan->columns(), push ? 1 : stride});
        }
        outputs[id] = op.outputs;
        op.prepare = [plan] { return std::make_shared<KernelWorkspace>(*plan); };
        op.apply = [plan, needs_input, all_rows](const byom::Mat& in, Eigen::Ref<byom::Mat> out, void* storage) {
            auto& work = *static_cast<KernelWorkspace*>(storage);
            const int rows = in.rows();
            for (int s = 0; s < plan->slots; ++s) {
                auto& kernel = *work.kernels[s];
                auto* learner = needs_input ? nullptr : work.learners[s];
                const double* inputs = in.col(plan->offset(s)).data();
                const double* scalar = plan->width == 1 && plan->streams.size() == 1 ?
                    kernel.output(plan->streams.front()) : nullptr;
                if (all_rows && scalar && kernel.column) {
                    kernel.column(kernel, in.data(), inputs, out.col(s).data(), rows, plan->streams.front());
                    continue;
                }
                for (int r = 0; r < rows;) {
                    const emc2::Row p{in.data() + r, rows, r}, x{inputs + r, rows, r};
                    evaluate(kernel, learner, plan->action[r], p, x);
                    do {
                        if (scalar) out(r, s) = *scalar;
                        else work.write(*plan, out, r, s);
                    } while (++r < rows && plan->action[r] == KernelPlan::Repeat);
                    if (learner) learner->update(p, x);
                }
            }
        };
        op.step = [plan, needs_input](const byom::Mat& in, Eigen::Ref<byom::Mat> out, void* storage, int r) {
            auto& work = *static_cast<KernelWorkspace*>(storage);
            const emc2::Row p{in.data(), 1, r};
            for (int s = 0; s < plan->slots; ++s) {
                if (plan->action[r] != KernelPlan::Repeat) {
                    auto* learner = needs_input ? nullptr : work.learners[s];
                    evaluate(*work.kernels[s], learner, plan->action[r], p, {in.data() + plan->offset(s), 1, r});
                    if (learner && !work.pending.empty()) learner->save(work.saved(*plan, r, s));
                }
                work.write(*plan, out, 0, s);
            }
        };
        if (!needs_input) op.advance = [plan](const byom::Mat& in, void* storage, int r) {
            if (plan->action[r] == KernelPlan::Repeat) return;
            auto& work = *static_cast<KernelWorkspace*>(storage);
            const emc2::Row p{in.data(), 1, r};
            for (int s = 0; s < plan->slots; ++s) {
                auto* k = work.learners[s];
                if (!work.pending.empty()) k->restore(work.saved(*plan, r, s));
                k->update(p, {in.data() + plan->offset(s), 1, r});
            }
        };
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
