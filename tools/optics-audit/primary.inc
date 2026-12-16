// Compiled only in the temporary diagnostic package. All distances at the R
// boundary are mm. Film and rear-plane samples are explicit, bypassing only
// the random proposal. GenerateRay's two native optical stages run in order.
struct OpticsAudit {
  static Rcpp::NumericMatrix primary(Rcpp::NumericMatrix lens, Rcpp::NumericMatrix inputs,
                                     double focus, double aperture, int axis, bool fitted) {
    auto data = lensElements(lens);
    auto profile = ReadPolynomialLens(lens);
    Transform pose;
    AnimatedTransform tr(&pose, 0, &pose, 1);
    RealisticCamera cam(tr, 0, 1, aperture, 1, 1, focus, false, data, .055, 1, 1,
                        vec3f(0,1,0), pose, point3f(0,0,1), profile, false);
    cam.PreparePolynomialStop();
    const Float rear = cam.LensRearZ(), mm = .001f;
    const Float front = cam.LensFrontZ() + (axis ? ghost::adapter_length()*mm : 0);
    Rcpp::NumericMatrix out(inputs.nrow(), 10);
    for (int i=0; i<inputs.nrow(); ++i) {
      point3f film(inputs(i,0)*mm,inputs(i,1)*mm,0);
      point3f pupil(inputs(i,2)*mm,inputs(i,3)*mm,rear);
      Ray ray;
      auto result = fitted ? profile->Evaluate(film,pupil,1,cam.polynomialStop,0,&ray)
                           : PolynomialLens::Result::fallback;
      out(i,1) = result == PolynomialLens::Result::transmitted;
      if (result == PolynomialLens::Result::blocked ||
          (result == PolynomialLens::Result::fallback &&
           !cam.TraceLensesFromFilm(Ray(film,unit_vector(pupil-film)),&ray))) continue;
      auto o=ray.origin();
      auto d=unit_vector(ray.direction());
      ghost::AdapterRay a{float(o[0]/mm),float(o[1]/mm),float((front-o[2])/mm),
                          float(d[0]),float(d[1]),float(-d[2])};
      out(i,2)=1;
      out(i,7)=a.x; out(i,8)=a.y; out(i,9)=a.z;
      if (axis && !ghost::reverse_adapter(a,axis)) continue;
      out(i,0)=1;
      out(i,3)=a.x-a.z*a.dx/a.dz;
      out(i,4)=a.y-a.z*a.dy/a.dz;
      out(i,5)=a.dx/a.dz;
      out(i,6)=a.dy/a.dz;
    }
    out.attr("rear_mm")=rear/mm;
    return out;
  }
};

// [[Rcpp::export]]
Rcpp::NumericMatrix audit_primary(Rcpp::NumericMatrix lens, Rcpp::NumericMatrix inputs,
                                  double focus, double aperture, int axis, bool fitted) {
  return OpticsAudit::primary(lens, inputs, focus, aperture, axis, fitted);
}
extern thread_local std::vector<int>* audit_visits;
// [[Rcpp::export]]
Rcpp::IntegerVector audit_visits_rcpp(Rcpp::NumericMatrix glass, Rcpp::List exact,
                                      Rcpp::NumericVector input, int pair, double stop) {
  auto model = GhostOptics::Read(glass,exact);
  std::vector<int> visits;
  GhostOptics::Output out;
  bool fitted;
  audit_visits=&visits;
  model->Transfer(pair-1,{input[0],input[1],input[2],input[3]},stop,out,fitted);
  audit_visits=nullptr;
  return Rcpp::wrap(visits);
}
