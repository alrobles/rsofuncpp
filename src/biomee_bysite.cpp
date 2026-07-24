// BiomeE C++17 backend -- Stage 2 scaffold (work in progress).
//
// The numerical BiomeE core (cohort demography, allometry, soil
// biogeochemistry and land-use dynamics) is not ported yet; see biomee.h for
// the frozen data model and planned entry point. The public R API dispatches to
// the Stage 1 base-R reference for now. This translation unit exists so the
// C++17 data model is exercised by the package build; it exposes only a
// capability flag used by the (skipped) C++-vs-R tests.

#include <Rcpp.h>
#include "biomee.h"

// [[Rcpp::export]]
bool biomee_cpp_ready() {
  // Returns TRUE once run_biomee_bysite_impl() is implemented and validated
  // against the Stage 1 reference. Kept FALSE while the port is in progress.
  return false;
}
