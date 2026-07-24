#include <Rcpp.h>
using namespace Rcpp;

//' Dummy exported function for package load
//' @keywords internal
// [[Rcpp::export]]
bool rsofuncpp_ok() {
  return true;
}
