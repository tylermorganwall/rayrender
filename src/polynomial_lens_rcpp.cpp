#include "polynomial_lens_rcpp.h"
#include "core/camera.h"
#include "core/ghost_optics.h"
#include <chrono>

static float ReadIrisShape(const Rcpp::NumericMatrix &glass) {
  if (!glass.hasAttribute("iris_shape")) return 0;
  double shape = Rcpp::as<double>(glass.attr("iris_shape"));
  if (shape != std::floor(shape) || shape < -3 || shape > 32 || shape == 1 || shape == 2)
    Rcpp::stop("Invalid glass iris shape.");
  return float(shape);
}

static FrontAttachment ReadFrontFilter(Rcpp::NumericMatrix descriptor) {
  FrontAttachment filter;
  auto &model = filter.model;
  if (descriptor.hasAttribute("split_diopter")) {
    Rcpp::NumericVector settings = descriptor.attr("split_diopter");
    if (settings.size() != 4 || descriptor.nrow() < 1 || descriptor.ncol() != 4)
      Rcpp::stop("Invalid split-field diopter.");
    for (double value : settings)
      if (!std::isfinite(Float(value))) Rcpp::stop("Diopter settings must be finite.");
    if (settings[0] < 0 || settings[3] < 0) Rcpp::stop("Invalid diopter power or distance.");
    double angle = settings[1] * (M_PI / 180);
    model.kind = front::front_split;
    model.nx = std::cos(angle);
    model.ny = std::sin(angle);
    model.power = settings[0];
    model.offset = settings[2] / 1000;
    filter.distance = settings[3] / 1000;
  } else if (descriptor.hasAttribute("front_optic")) {
    Rcpp::NumericVector s = descriptor.attr("front_optic");
    if (s.size() != 9 || descriptor.nrow() < 1 || descriptor.ncol() != 4)
      Rcpp::stop("Invalid front attachment descriptor.");
    for (double value : s)
      if (!std::isfinite(float(value))) Rcpp::stop("Front attachment settings must be finite.");
    if (s[0] != std::floor(s[0]) || s[0] < front::front_closeup || s[0] > front::front_prism ||
        s[1] < 0 || s[4] <= 0 || s[5] < 0 || s[6] <= 0 || s[7] < 0 || s[7] >= 90 ||
        s[8] != std::floor(s[8]) || s[8] < 2 || s[8] > 32)
      Rcpp::stop("Invalid front attachment settings.");
    double angle = s[2] * (M_PI / 180);
    model = {int(s[0]), float(std::cos(angle)), float(std::sin(angle)), float(s[3]/1000),
             float(s[1]), float(s[4]/1000), float(s[6]), float(std::tan(s[7]*(M_PI/180))), int(s[8])};
    filter.distance = s[5] / 1000;
  }
  if (model.kind != front::front_none) {
    // A concave front surface can protrude past its vertex at the rim.
    double radius = -descriptor(0, 0);
    if (radius > 0) {
      double rim = std::min(radius, descriptor(0, 3) / 2);
      filter.rimOffset += rim * rim / (radius + std::sqrt((radius-rim)*(radius+rim))) / 1000;
    }
  }
  return filter;
}

float ReadSqueeze(Rcpp::NumericMatrix descriptor) {
  if (!descriptor.hasAttribute("adapter_squeeze")) return 1.5f;
  float ratio = Rcpp::as<float>(descriptor.attr("adapter_squeeze"));
  if (!(ratio > 1 && ratio <= 3)) Rcpp::stop("Invalid anamorphic squeeze.");
  return ratio;
}

std::vector<LensMount> ReadLensStack(Rcpp::NumericMatrix descriptor) {
  std::vector<LensMount> stack;
  if (!descriptor.hasAttribute("adapter_stack")) return stack;
  Rcpp::List list = descriptor.attr("adapter_stack");
  for (int i=0; i<list.size(); ++i) {
    Rcpp::List item = list[i];
    Rcpp::NumericMatrix carrier(1,4);
    // The next ideal plate clears the entire preceding entrance rim.
    if (stack.empty()) {
      carrier(0,0) = descriptor(0,0);
      carrier(0,3) = descriptor(0,3);
    } else {
      const auto &last = stack.back();
      carrier(0,0) = last.axis ? ghost::adapter_radius(0,last.squeeze) : last.glass.front;
      carrier(0,3) = last.axis ? ghost::adapter_diameter(0) : 2*last.glass.radius;
    }
    for (auto key : {"front_glass","split_diopter","front_optic","adapter_squeeze"})
      if (item.containsElementNamed(key)) carrier.attr(key) = item[key];
    LensMount m;
    if (item.containsElementNamed("adapter_axis")) m.axis = Rcpp::as<int>(item["adapter_axis"]);
    m.squeeze = ReadSqueeze(carrier);
    m.glass = GhostOptics::ReadAttachment(carrier);
    m.ideal = ReadFrontFilter(carrier);
    if (m.axis < 0 || m.axis > 2 ||
        (m.axis!=0) + (m.glass.index!=0) + (m.ideal.model.kind!=0) != 1)
      Rcpp::stop("Invalid optical attachment in stack.");
    stack.push_back(m);
  }
  return stack;
}

static LensIris ReadLensIris(Rcpp::NumericMatrix d) {
  LensIris iris;
  auto &m = iris.model;
  m.shape = ReadIrisShape(d);
  if (d.ncol() != 4) Rcpp::stop("Invalid lens dimensions.");
  for (int i=0; i<d.nrow(); ++i)
    if (d(i,0)==0) m.fullRadius = .0005f*d(i,3);
  if (d.hasAttribute("iris_controls")) {
    Rcpp::NumericVector a = d.attr("iris_controls");
    if (a.size()!=10) Rcpp::stop("Invalid aperture controls.");
    for (double x:a) if (!std::isfinite(float(x))) Rcpp::stop("Nonfinite iris setting.");
    m.cs=a[0]; m.sn=a[1]; m.curve=a[2]; m.obstruction=a[3]; m.apodization=a[4]; m.vignette=a[5];
    iris.film = pupil::film_basis(a[6],a[7],a[8],a[9]);
  }
  if (d.hasAttribute("iris_mask")) {
    Rcpp::NumericMatrix a = d.attr("iris_mask");
    if (a.size()==0 || a.size()>INT_MAX) Rcpp::stop("Invalid aperture mask dimensions.");
    m.width=a.nrow(); m.height=a.ncol();
    iris.pixels.resize((a.size()+3)/4);
    for (int i=0; i<a.size(); ++i) {
      if (!(a[i]>=0 && a[i]<=1)) Rcpp::stop("Invalid aperture mask transmission.");
      iris.pixels[i/4][i%4]=a[i];
    }
  }
  return iris;
}

std::shared_ptr<const PolynomialLens> ReadPolynomialLens(Rcpp::NumericMatrix descriptor) {
  if (!descriptor.hasAttribute("polynomial_optics") && !descriptor.hasAttribute("pupil_optics"))
    return nullptr;
  FrontAttachment filter = ReadFrontFilter(descriptor);
  if (descriptor.hasAttribute("pupil_optics")) {
    Rcpp::NumericVector settings = descriptor.attr("pupil_optics");
    if (settings.size() != 12 || descriptor.nrow() != 1 || descriptor.ncol() != 4 ||
        !(descriptor(0,1) > 0 && descriptor(0,3) > 0))
      Rcpp::stop("Invalid analytic pupil descriptor.");
    for (double value : settings)
      if (!std::isfinite(float(value))) Rcpp::stop("Invalid analytic pupil setting.");
    const auto *s = settings.begin();
    pupil::PupilModel model{float(s[0]), float(s[1]), float(s[2]), float(s[3]),
      float(s[4]), float(s[5]), float(s[6]), float(s[7]),
      float(std::tan(s[8]*M_PI/180)), float(std::tan(s[9]*M_PI/180)),
      float(s[10]/1000), float(s[11]/1000)};
    // A tilted pupil extends in front of its central vertex. Place the
    // attachment beyond the foremost rim even at zero specified clearance.
    double tilt = std::hypot(model.tiltX, model.tiltY);
    filter.rimOffset = .0005 * descriptor(0, 3) * tilt / std::hypot(1., tilt);
    auto lens = std::make_shared<PolynomialLens>(model,filter);
    lens->iris = ReadLensIris(descriptor);
    lens->stack = ReadLensStack(descriptor);
    if (filter.model.kind) lens->stack.push_back({filter});
    else if (!lens->stack.empty()) lens->stack.front().ideal.rimOffset = filter.rimOffset;
    return lens;
  }
  Rcpp::NumericMatrix input = descriptor.attr("polynomial_optics");
  if (input.ncol() != 4 || input.nrow() < PolynomialLens::firstCoefficient ||
      input.nrow() > PolynomialLens::maxRecords)
    Rcpp::stop("Invalid polynomial lens dimensions.");
  PolynomialLens::Records data(input.nrow());
  for (int j = 0; j < 4; ++j)
    for (int i = 0; i < input.nrow(); ++i)
      data[i][j] = input(i, j);
  auto lens = std::make_shared<PolynomialLens>(std::move(data), filter);
  lens->iris = ReadLensIris(descriptor);
  lens->stack = ReadLensStack(descriptor);
  lens->squeeze = ReadSqueeze(descriptor);
  lens->glassAdapter = GhostOptics::ReadAttachment(descriptor);
  if (descriptor.hasAttribute("ghost_optics")) {
    lens->ghosts = GhostOptics::Read(descriptor, descriptor.attr("ghost_optics"), lens->iris);
    // Older descriptors stored the assembly orientation only in the ghost fit.
    lens->adapterAxis = lens->ghosts->Axis();
  }
  if (descriptor.hasAttribute("adapter_axis")) {
    int axis = Rcpp::as<int>(descriptor.attr("adapter_axis"));
    if (axis < 0 || axis > 2 || (lens->ghosts && axis != lens->ghosts->Axis()))
      Rcpp::stop("Invalid or inconsistent lens adapter axis.");
    lens->adapterAxis = axis;
  }
  if (lens->adapterAxis || lens->glassAdapter.index || filter.model.kind) {
    lens->stack.push_back({filter,lens->glassAdapter,lens->adapterAxis,lens->squeeze});
  }
  return lens;
}

namespace {
std::vector<Float> lensElements(Rcpp::NumericMatrix prescription) {
  if (prescription.nrow() == 0 || prescription.ncol() != 4)
    Rcpp::stop("A lens prescription must have four columns.");
  std::vector<Float> data;
  for (int i = 0; i < prescription.nrow(); ++i) {
    for (int j = 0; j < 4; ++j) {
      Float v = prescription(i, j);
      if (!std::isfinite(v))
        Rcpp::stop("Lens elements must be finite.");
      data.push_back(v);
    }
  }
  return data;
}
} // namespace

// [[Rcpp::export]]
Rcpp::NumericMatrix fit_polynomial_lens_rcpp(Rcpp::NumericMatrix prescription, double film_size,
                                             double focus_distance) {
  auto data = lensElements(prescription);
  Float aperture = 0;
  for (size_t i = 0; i < data.size(); i += 4)
    if (data[i] == 0)
      aperture = std::max(aperture, data[i + 3]);
  Transform pose;
  AnimatedTransform tr(&pose, 0, &pose, 1);
  RealisticCamera reference(tr, 0, 1, aperture, 1, 1, focus_distance, false, data, film_size / 1000,
                            1, 1, vec3f(0, 1, 0), pose, point3f(0, 0, 1), nullptr, false);
  auto profile = PolynomialLens::Fit(reference);
  const auto &records = profile.Data();
  Rcpp::NumericMatrix result(records.size(), 4);
  for (int j = 0; j < 4; ++j)
    for (int i = 0; i < result.nrow(); ++i)
      result(i, j) = records[i][j];
  return result;
}

// [[Rcpp::export]]
Rcpp::NumericVector compare_polynomial_lens_rcpp(Rcpp::NumericMatrix prescription, double film_size,
                                                 double focus_distance, double aperture,
                                                 double scale, int samples,
                                                 bool time_reference = false) {
  using Clock = std::chrono::steady_clock;
  const auto start = Clock::now();
  auto profile = ReadPolynomialLens(prescription);
  if (!profile || profile->HasAnalyticPupil() || samples <= 0)
    Rcpp::stop("A fitted profile and positive sample count are required.");
  auto data = lensElements(prescription);
  Transform pose;
  AnimatedTransform transform(&pose, 0, &pose, 1);
  RealisticCamera camera(transform, 0, 1, aperture, 3, 2, focus_distance, false, data,
                         film_size / 1000, scale, 1, vec3f(0, 1, 0), pose, point3f(0, 0, 1),
                         profile);
  double profileSetup = std::chrono::duration<double>(Clock::now() - start).count();
  double referenceSetup = NA_REAL;
  if (time_reference) {
    auto original = lensElements(prescription);
    const auto begin = Clock::now();
    RealisticCamera reference(transform, 0, 1, aperture, 3, 2, focus_distance, false, original,
                              film_size / 1000, scale, 1, vec3f(0, 1, 0), pose, point3f(0, 0, 1));
    referenceSetup = std::chrono::duration<double>(Clock::now() - begin).count();
  }
  auto stats = profile->Compare(camera, samples);
  return Rcpp::NumericVector::create(
      Rcpp::_["samples"] = samples, Rcpp::_["transmitted"] = stats.transmitted,
      Rcpp::_["fitted"] = stats.fitted, Rcpp::_["blocked"] = stats.blocked,
      Rcpp::_["mismatches"] = stats.mismatches, Rcpp::_["max_position"] = stats.maxPosition,
      Rcpp::_["max_direction"] = stats.maxDirection, Rcpp::_["profile_setup_s"] = profileSetup,
      Rcpp::_["glass_setup_s"] = referenceSetup);
}

// [[Rcpp::export]]
Rcpp::List fit_ghost_optics_rcpp(Rcpp::NumericMatrix glass, int axis, Rcpp::NumericVector coating_nm) {
  return GhostOptics(glass, axis, coating_nm).Fit();
}

// [[Rcpp::export]]
Rcpp::NumericMatrix ghost_transfers_rcpp(Rcpp::NumericMatrix glass, Rcpp::List spec,
                                         Rcpp::NumericMatrix rays, int pair, double iris,
                                         Rcpp::Nullable<Rcpp::NumericVector> sensor = R_NilValue) {
  GhostOptics::Sensor film{};
  if (sensor.isNotNull()) {
    Rcpp::NumericVector dims(sensor);
    if (dims.size() != 3 || !(dims[0] > 0 && dims[1] > 0 && dims[2] > 0))
      Rcpp::stop("Expected rear spacing, sensor width and height in mm.");
    film = {dims[0], dims[1], dims[2]};
  }
  auto model = GhostOptics::Read(glass, spec, ReadLensIris(glass));
  if (rays.ncol() != 4 || pair < 1 || size_t(pair) > model->PairCount())
    Rcpp::stop("Invalid ghost ray probe.");
  Rcpp::NumericMatrix result(rays.nrow(), 11);
  for (int i=0; i<rays.nrow(); ++i) {
    GhostOptics::Input input{rays(i,0),rays(i,1),rays(i,2),rays(i,3)};
    GhostOptics::Output out{};
    bool fitted=false;
    result(i,0)=model->Transfer(pair-1,input,iris,out,fitted, sensor.isNull() ? nullptr : &film);
    result(i,1)=fitted;
    for (int c=0;c<9;++c) result(i,c+2)=out[c];
  }
  return result;
}
