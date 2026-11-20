#include <RcppEigen.h>
#include <cmath>
using namespace Rcpp;

// Data-fit terms of the negative log-likelihood, with R = W * H^T - B:
//   [0] sum(asinh(R)^2) / (2 sigma^2)
//   [1] 0.5 * sum(log(1 + R^2)), the log-Jacobian of the arcsinh transform
// [[Rcpp::export]]
Eigen::Vector2d compute_obj_terms_eigen(const Eigen::MatrixXd& W,
                                        const Eigen::MatrixXd& H,
                                        const Eigen::MatrixXd& B,
                                        double sigma) {
  Eigen::MatrixXd R = W * H.transpose() - B;

  double sum_asinh2 = 0.0;
  double sum_log_jac = 0.0;
  const int n = R.size();
  const double* r_ptr = R.data();

  for (int i = 0; i < n; i++) {
    double r = r_ptr[i];
    double asinh_val = std::asinh(r);
    sum_asinh2 += asinh_val * asinh_val;
    sum_log_jac += std::log1p(r * r);
  }

  Eigen::Vector2d out;
  out(0) = sum_asinh2 / (2.0 * sigma * sigma);
  out(1) = 0.5 * sum_log_jac;
  return out;
}
