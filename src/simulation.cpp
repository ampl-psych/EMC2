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
            double tail = gsl_ran_ugaussian_tail(1/std::sqrt(a*split));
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
    TrialGenerator result;
    result.responses = as<std::vector<std::string>>(Rf_getAttrib(data["R"],R_LevelsSymbol));
    auto column = [&](const std::string& name) {
        auto i = std::find(parameters.begin(),parameters.end(),name);
        if (i == parameters.end()) stop("Missing simulator parameter: %s",name);
        return int(i-parameters.begin());
    };
    const std::string type = as<std::string>(model["c_name"]);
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
        int location = column("location"), scale = column("scale"), cut = column("cut");
        bool probit = type == "ORDERED_PROBIT";
        result.draw = [location,scale,cut,probit](const byom::Mat& p, int, std::vector<int>& response, std::vector<double>& time) {
            double latent = p(0,location)+p(0,scale)*(probit ? R::rnorm(0,1) : R::rlogis(0,1));
            double threshold = p(0,cut); int choice = 0;
            while (choice+1 < p.rows() && latent > threshold) {
                ++choice;
                if (choice+1 < p.rows()) threshold += std::exp(p(choice,cut));
            }
            response[0] = choice+1; time[0] = NA_REAL; return -1;
        };
    } else if (type == "AccumulatR") {
        const auto* api = &accumulatr::simulation_api();
        List spec = model["spec"], prep = spec["prep"], observation = prep["observation"], components = prep["components"];
        result.ranks = as<int>(observation["n_outcomes"]);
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
        std::vector<double> onsets(data.nrows(),NA_REAL);
        if (data.containsElementNamed("onset")) onsets = as<std::vector<double>>(data["onset"]);
        auto runtime = std::make_shared<byom::Mat>(rows_per_trial,defaults.ncol());
        auto labels = std::make_shared<std::vector<const char*>>(result.ranks);
        auto responses = result.responses;
        result.draw = [api,program,workspace,initial,source,component,onsets,runtime,labels,responses,rows_per_trial]
            (const byom::Mat& p, int trial, std::vector<int>& response, std::vector<double>& time) {
            int first = trial*rows_per_trial;
            for (int j = 0; j < runtime->cols(); ++j) for (int r = 0; r < rows_per_trial; ++r)
                (*runtime)(r,j) = source(first+r,j) < 0 ? initial(first+r,j) : p(r,source(first+r,j));
            int chosen = api->draw(program.get(),workspace.get(),runtime->data(),rows_per_trial,runtime->cols(),
                component[trial],onsets.data()+first,labels->data(),time.data());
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
