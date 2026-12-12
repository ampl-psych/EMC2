#pragma once
#include <vector>
#include <string>
#include <algorithm>
struct Mat {
    int nrow = 0, ncol = 0;
    std::vector<double> data;
    Mat() = default;
    Mat(int r, int c) : nrow(r), ncol(c), data(r*c) {}
    double* colptr(int j) { return data.data() + j*nrow; }
    const double* colptr(int j) const { return data.data() + j*nrow; }
    double& operator()(int r, int c) { return data[c*nrow+r]; }
    double operator()(int r, int c) const { return data[c*nrow+r]; }
};
