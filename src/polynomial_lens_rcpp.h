#ifndef RAYRENDER_POLYNOMIAL_LENS_RCPP_H
#define RAYRENDER_POLYNOMIAL_LENS_RCPP_H
#include <Rcpp.h>
#include "core/polynomial_lens.h"

std::shared_ptr<const PolynomialLens> ReadPolynomialLens(Rcpp::NumericMatrix descriptor);
#endif
