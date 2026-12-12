#include <Rcpp.h>
#include <vector>

// Cost of one unit: donor part (row i1) minus receiver part (column i1).
// Raw pointer loops: no sugar temporaries, no bounds-checked accessors.
// [[Rcpp::export]]
double costTotiCPP(long i1, const Rcpp::NumericMatrix & flow,
                   const Rcpp::NumericMatrix & cost,
                   bool averaged = true,
                   bool absolute = false) {
    const R_xlen_t nr = flow.nrow(), nc = flow.ncol();
    if (cost.nrow() != nr || cost.ncol() != nc)
        Rcpp::stop("'flow' and 'cost' must have the same dimensions.");
    if (i1 < 1 || i1 > nr || i1 > nc)
        Rcpp::stop("'i1' is out of range.");
    const R_xlen_t i = static_cast<R_xlen_t>(i1) - 1; // R index -> C++ index
    const double * f = flow.begin();
    const double * c = cost.begin();
    double res = 0.0;

    // A donor unit (outflow > 0): row i, strided access.
    double outflow = 0.0, outcost = 0.0;
    for (R_xlen_t j = 0; j < nc; ++j) {
        const R_xlen_t k = i + j * nr;
        outflow += f[k];
        outcost += f[k] * c[k];
    }
    if (outflow > 0) res += outcost / (averaged ? outflow : 1.0);

    // A receiver unit (inflow > 0): column i, contiguous access.
    double inflow = 0.0, incost = 0.0;
    const double * fc = f + i * nr;
    const double * cc = c + i * nr;
    for (R_xlen_t k = 0; k < nr; ++k) {
        inflow += fc[k];
        incost += fc[k] * cc[k];
    }
    if (inflow > 0)
        res += (absolute ? 1.0 : -1.0) * incost / (averaged ? inflow : 1.0);
    return res;
}

// Cost of all units in ONE contiguous sweep of the matrices (O(n^2)), instead
// of n calls that each walk a row with a stride of n.
// [[Rcpp::export]]
Rcpp::NumericVector costTotCPP(const Rcpp::NumericMatrix & flow,
                               const Rcpp::NumericMatrix & cost) {
    const R_xlen_t n = flow.nrow();
    if (flow.ncol() != n || cost.nrow() != n || cost.ncol() != n)
        Rcpp::stop("'flow' and 'cost' must be square matrices of the same size.");
    const double * f = flow.begin();
    const double * c = cost.begin();
    std::vector<double> outflow(n, 0.0), outcost(n, 0.0);
    Rcpp::NumericVector res(n);

    std::vector<double> inflow(n), incost(n);
    for (R_xlen_t j = 0; j < n; ++j) {
        double in = 0.0, inc = 0.0;
        const double * fc = f + j * n;
        const double * cc = c + j * n;
        for (R_xlen_t i = 0; i < n; ++i) {
            const double w = fc[i] * cc[i];
            outflow[i] += fc[i];
            outcost[i] += w;
            in  += fc[i];
            inc += w;
        }
        inflow[j] = in;
        incost[j] = inc;
    }
    for (R_xlen_t i = 0; i < n; ++i) {
        double r = 0.0;
        if (outflow[i] > 0) r += outcost[i] / outflow[i];  // Donor
        if (inflow[i]  > 0) r += -incost[i] / inflow[i];   // Receiver
        res[i] = r;
    }
    return res;
}

// [[Rcpp::export]]
Rcpp::NumericMatrix as_matrix_transport(Rcpp::List & x, double dim_mat) {
    const R_xlen_t n = static_cast<R_xlen_t>(dim_mat);
    Rcpp::NumericMatrix res(n, n); // Zero-initialised square matrix.
    Rcpp::IntegerVector from = x[0], to = x[1];
    Rcpp::NumericVector mass = x[2];
    const R_xlen_t m = from.size();
    if (to.size() != m || mass.size() != m)
        Rcpp::stop("'from', 'to' and 'mass' must have the same length.");
    double * r = res.begin();
    for (R_xlen_t k = 0; k < m; ++k) {
        const R_xlen_t a = from[k] - 1, b = to[k] - 1;
        if (a < 0 || b < 0 || a >= n || b >= n)
            Rcpp::stop("Transport index out of range.");
        if (a == b) continue; // No flows on the diagonal (unit to itself).
        r[a + b * n] = mass[k];
    }
    return res;
}
