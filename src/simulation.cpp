#include "simulation.hpp"
#include "tools.h"
#include <AccumulatR/api.hpp>
#include <memory>

namespace {
// Drugowitsch's alternating-series rejection sampler, as used in WienR.
// https://github.com/RaphaelHartmann/WienR/blob/master/src/rwiener.cpp
bool accept_exit(double log_proposal, double c) {
    const double z = std::log(R::runif(0,1)) + log_proposal;
    double bound = -c;
    for (int k = 3; ; k += 4) {
        if (z > bound) return false;
        bound = logdiff(bound, std::log(double(k))-c*k*k);
        if (z < bound) return true;
        bound = logsum(bound, std::log(double(k+2))-c*(k+2)*(k+2));
    }
}
double symmetric_exit(double drift, double distance) {
    const double v = std::abs(drift*distance), v2 = v*v, split = 2.5;
    if (v > 1) {
        const double large = -std::log(M_PI)+2*std::log(2.)-.5*std::log(2*M_PI);
        for (;;) {
            const double z = R::rnorm(0,1), h = .5*z*z;
            const double root = v+h+std::sqrt(h)*std::sqrt(2*v+h);
            const double t = R::runif(0,1) <= 1/(1+v/root) ? 1/root : (root/v)/v;
            if (t <= split ? accept_exit(-1/(2*t),1/(2*t)) :
                accept_exit(large-1/(2*t)-1.5*std::log(t),M_PI*M_PI*t/8)) return distance*distance*t;
        }
    }
    const double rate = (4*v2+M_PI*M_PI)/8, a = (3+std::sqrt(9+4*v2))/6;
    const double shift = -std::sqrt((a-1)/a)*v, cosh2 = std::exp(v)+std::exp(-v);
    const double large = 2*M_PI*cosh2/(4*v2+M_PI*M_PI)*std::exp(-rate*split);
    const double small = std::sqrt(a)*cosh2*std::exp(shift)*std::erfc(1/std::sqrt(2*a*split));
    for (;;) {
        if (R::runif(0,small+large) < small) {
            double tail;
            do tail = std::abs(R::rnorm(0,1)); while (tail*tail*a*split < 1);
            double t = 1/(a*tail*tail);
            if (accept_exit(-1/(2*a*t)+shift+v2*t/2,1/(2*t))) return distance*distance*t;
        } else {
            double t = split-std::log(R::runif(0,1))/rate;
            if (accept_exit(-M_PI*M_PI*t/8,M_PI*M_PI*t/8)) return distance*distance*t;
        }
    }
}
void diffusion(double a, double drift, double start, int& response, double& time) {
    double x = start*a;
    time = 0;
    for (;;) {
        const double low = x, high = a-x, distance = std::min(low,high);
        time += symmetric_exit(drift,distance);
        if (R::runif(0,1) < R::plogis(2*drift*distance,0,1,true,false)) {
            if (high <= low) { response = 2; return; }
            x += distance;
        } else {
            if (low <= high) { response = 1; return; }
            x -= distance;
        }
    }
}
}

TrialGenerator prepare_simulator(const Rcpp::List& model, const Rcpp::DataFrame& data,
                                 const std::vector<std::string>& parameters, int rows_per_trial) {
    using namespace Rcpp;
    const std::string type = as<std::string>(model["c_name"]);
    auto column = [&](const std::string& name) {
        auto i = std::find(parameters.begin(),parameters.end(),name);
        if (i == parameters.end()) stop("Missing simulator parameter: %s",name);
        return int(i-parameters.begin());
    };
    if (model.containsElementNamed("angles"))
        return circular_simulator(model["angles"], type != "CDM", column);
    TrialGenerator result;
    result.responses = as<std::vector<std::string>>(Rf_getAttrib(data["R"],R_LevelsSymbol));
    if (type == "DDM") {
        std::vector<int> c;
        for (const auto& name : {"v","a","sv","t0","st0","s","Z","SZ"}) c.push_back(column(name));
        result.draw = [c](const byom::Mat& p, int, std::vector<int>& response, std::vector<double>& time) {
            const double s = p(0,c[5]), z = p(0,c[6]);
            const double drift = (p(0,c[0])+p(0,c[2])*R::rnorm(0,1))/s;
            const double start = z+2*p(0,c[7])*std::min(z,1-z)*(R::runif(0,1)-.5);
            diffusion(p(0,c[1])/s,drift,start,response[0],time[0]);
            time[0] += p(0,c[3])+p(0,c[4])*R::runif(0,1);
            return -1;
        };
    } else if (type == "MULTINOMIAL_PROBIT") {
        int utility = column("utility");
        result.draw = [utility](const byom::Mat& p, int, std::vector<int>& response, std::vector<double>& time) {
            time[0] = NA_REAL;
            double best = -INFINITY;
            for (int r = 0; r < p.rows(); ++r) {
                const double u = p(r, utility) + R::rnorm(0, 1);
                if (u > best) { best = u; response[0] = r + 1; }
            }
            return -1;
        };
    } else if (type == "MULTINOMIAL_LOGIT") {
        int utility = column("utility");
        result.draw = [utility](const byom::Mat& p, int, std::vector<int>& response, std::vector<double>& time) {
            const double max = p.col(utility).maxCoeff();
            double total = 0;
            for (int r = 0; r < p.rows(); ++r) total += std::exp(p(r,utility)-max);
            double u = R::runif(0,total); int choice = 0;
            while (choice+1 < p.rows() && (u -= std::exp(p(choice,utility)-max)) > 0) ++choice;
            response[0] = choice+1; time[0] = NA_REAL; return -1;
        };
    } else if (type == "ORDERED_PROBIT" || type == "ORDERED_LOGIT") {
        const int location = column("location"), scale = column("scale");
        const int cuts = result.responses.size() - 1, first = column(cuts == 1 ? "cut" : "cut1");
        bool probit = type == "ORDERED_PROBIT";
        result.draw = [=](const byom::Mat& p, int, std::vector<int>& response, std::vector<double>& time) {
            double latent = p(0,location)+p(0,scale)*(probit ? R::rnorm(0,1) : R::rlogis(0,1));
            int choice = 0;
            while (choice < cuts && latent > p(0, first + choice)) ++choice;
            response[0] = choice+1; time[0] = NA_REAL; return -1;
        };
    } else if (type == "AccumulatR") {
        const auto* api = &accumulatr::simulation_api();
        List spec = model["spec"], prep = spec["prep"], observation = prep["observation"], components = prep["components"];
        result.ranks = as<int>(observation["n_outcomes"]);
        for (int k = 2; k <= result.ranks; ++k) result.continuous.push_back("rt"+std::to_string(k));
        result.components = as<std::vector<std::string>>(components["ids"]);
        auto program = std::shared_ptr<void>(api->prepare(prep),api->destroy);
        auto workspace = std::shared_ptr<void>(api->workspace(program.get()),api->destroy_workspace);
        List bridge = data.attr("AccumulatR_bridge"), recipe = bridge["bridge"];
        NumericMatrix defaults = recipe["defaults"];
        CharacterMatrix sources = recipe["source_names"];
        byom::Mat initial = Eigen::Map<const byom::Mat>(defaults.begin(),defaults.nrow(),defaults.ncol());
        Eigen::MatrixXi source(defaults.nrow(),defaults.ncol());
        for (int j = 0; j < sources.ncol(); ++j) for (int r = 0; r < sources.nrow(); ++r)
            source(r,j) = CharacterVector::is_na(sources(r,j)) ? -1 : column(as<std::string>(sources(r,j)));
        std::vector<int> shifted;
        for (int row : as<std::vector<int>>(recipe["shifted"]))
            if (row < rows_per_trial) shifted.push_back(row);
        std::vector<int> component(data.nrows()/rows_per_trial,NA_INTEGER);
        if (data.containsElementNamed("component")) {
            CharacterVector labels = as<CharacterVector>(data["component"]);
            for (int t = 0; t < int(component.size()); ++t) if (!CharacterVector::is_na(labels[t*rows_per_trial])) {
                auto label = as<std::string>(labels[t*rows_per_trial]);
                auto found = std::find(result.components.begin(),result.components.end(),label);
                if (found == result.components.end()) stop("Unknown simulation component: %s",label);
                component[t] = found-result.components.begin()+1;
            }
        }
        auto onsets = std::make_shared<std::vector<double>>(data.nrows(),NA_REAL);
        if (data.containsElementNamed("onset")) *onsets = as<std::vector<double>>(data["onset"]);
        if (model.containsElementNamed("ss_info") && !Rf_isNull(model["ss_info"])) {
            result.onsets = onsets;
            List info = model["ss_info"];
            auto signal = as<std::vector<std::string>>(info["signal"]);
            for (int i = 0; i < int(result.responses.size()); ++i)
                if (std::find(signal.begin(), signal.end(), result.responses[i]) != signal.end())
                    result.delayed.push_back(i);
            result.delayed.push_back(rows_per_trial-1);
        }
        auto runtime = std::make_shared<byom::Mat>(rows_per_trial,defaults.ncol());
        auto labels = std::make_shared<std::vector<const char*>>(result.ranks);
        auto responses = result.responses;
        result.draw = [=](const byom::Mat& p, int trial, std::vector<int>& response,
                           std::vector<double>& time) mutable {
            int first = trial*rows_per_trial;
            for (int j = 0; j < runtime->cols(); ++j) for (int r = 0; r < rows_per_trial; ++r)
                (*runtime)(r,j) = source(first+r,j) < 0 ? initial(first+r,j) : p(r,source(first+r,j));
            for (int r : shifted) (*runtime)(r, 2) -= (*runtime)(r, 1);
            int chosen = api->draw(program.get(),workspace.get(),runtime->data(),rows_per_trial,runtime->cols(),
                component[trial],onsets->data()+first,labels->data(),time.data());
            for (int rank = 0; rank < int(response.size()); ++rank) {
                response[rank] = 0;
                if ((*labels)[rank]) {
                    auto found = std::find(responses.begin(),responses.end(),(*labels)[rank]);
                    if (found != responses.end()) response[rank] = found-responses.begin()+1;
                }
            }
            return chosen;
        };
    } else stop("No native sequential simulator for model '%s'",type);
    return result;
}
