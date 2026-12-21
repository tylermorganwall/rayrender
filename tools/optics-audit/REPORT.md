# Vertical anamorphic and Petzval optical audit

The surface-by-surface trace predicts the tall, oppositely tilted background bulbs. With the vertical Petzval focused at 2.95 m, an on-axis point is **2.87 times as wide as tall at 0.90 m**, and **0.52 times as wide as tall at 9.00 m**, after desqueeze. Rotating the glass, source and pupil together rotates the response by 90°. The summed flare ridge rotates from 0.26° to 90.26°. These results account for the portrait without a camera-axis or display correction. [Contact sheet](results/contact-sheet.jpg) · [Original-size bulb comparison](results/garland.jpg)

**One primary-ray transmission decision fails.** In the Cooke triplet control, a small error in the fitted objective’s exit ray crosses the front attachment’s critical angle. A native exact trace and an independent double-precision trace both reject that ray. The hybrid camera transmits it. The failing stage precedes the flare pass and rasterization. The audit adds diagnostic code, tests and retained outputs only. [One-ray regression](../../tests/testthat/test-anamorphic-rotation.R) · [Boundary measurements](results/boundary.csv)

## Six configurations

The control is the catalog’s 40 mm Cooke triplet. The portrait objective is the 85 mm Petzval. H and V specify the **powered optical meridian**. Magnification is absolute sensor x displacement per unit x slope divided by its y counterpart, measured with 0.002-slope offsets at focus. The width-to-height measure is the fixed-axis quantity q = √(Cxx/Cyy). A value below one means a taller spot. Each entry uses 524,288 independent-of-fit pupil locations. [Measurements](results/six_configurations.csv) · [Signed centroids, flux and covariance](results/convergence.csv)

| Objective | Adapter | Raw x/y magnification | Display x/y magnification | Display q at 0.90 m | Display q at 9.00 m |
|---|---|---:|---:|---:|---:|
| Cooke triplet | Bare | 1.0000 | 1.0000 | 1.000 | 1.000 |
| Cooke triplet | H | 0.6699 | 1.0048 | 0.229 | 1.838 |
| Cooke triplet | V | 1.4929 | 0.9953 | 4.365 | 0.544 |
| Petzval | Bare | 1.0000 | 1.0000 | 1.000 | 1.000 |
| Petzval | H | 0.6732 | 1.0098 | 0.349 | 1.918 |
| Petzval | V | 1.4855 | 0.9903 | 2.866 | 0.521 |

The nominal 1.5× display correction brings the two magnifications within 1% at this focus. The powered and unpowered meridians form different defocus patterns. The long axis changes sides of focus in both objectives. In raw and display coordinates, q_H × q_V equals one to numerical precision with rotated pupil samples. Doubling the high-density pupil integral from 262,144 to 524,288 changed q by at most 0.139% and flux by at most 0.037% across these twelve spots. Different sample counts give appreciably different q estimates for a thin spot at 4,096 samples. [Raw and display q](results/convergence.csv) · [Low-count measurements](results/direct.csv)

### The two bulbs in the supplied scene

The independent point-source calculation uses the camera pose and emitter centers from `ghost-portrait.R`. The second measurement renders the original 25 mm radius spheres at their original RGB values and radiance on black, with the 715 × 500 output, original film diagonal, 19.7 mm stop, ISO 500 and 2.95 m focus. The direct and reflected images are saved separately, in linear RGB. Angles below use optical x right, y up and are reported modulo 180°. [Scene definition](../../inst/extdata/petzval-portrait/ghost-portrait.R) · [Point PSFs](results/portrait.csv) · [Finite emitter measurements](results/garland.csv)

| Emitter | Depth from film | Reference point q | Reference tilt | Rendered sphere q | Rendered tilt |
|---|---:|---:|---:|---:|---:|
| Cool, #A8D5FF | 5.318 m | 0.372 | −74.25° | 0.821 | −74.20° |
| Warm, #FFCF8A | 5.495 m | 0.200 | +80.42° | 0.652 | +81.06° |

The finite bulbs fill out the narrow dimension of the PSF. The native exact and hybrid direct images give identical reported moments and total flux. The isolated RGB ghost images differ by 0.331% in normalized L1 and 0.000307% in flux. An on-axis point at the first bulb’s depth already has q = 0.373. Moving that point off axis introduces the measured tilt. These are measurements of the modeled prescription and subject depths. [Garland images](results/garland.jpg) · [Linear RGB](results/garland-linear.rds) · [Component errors](results/garland_comparison.csv)

## Optical path and coordinate conventions

| Stage | Implementation and behavior |
|---|---|
| Glass and stop | Columns of each prescription give signed radius, distance to the next vertex, index after the surface and clear diameter in mm. Index zero denotes the centered circular iris. Both bare objectives are rotationally symmetric. [Triplet](../../inst/extdata/lenses/triplet.lens) · [Petzval](../../inst/extdata/petzval-portrait/petzval-85mm.lens) |
| Front converter | The Galilean attachment has vertices at 0, 2, 26.6667 and 32.6667 mm, radii −30, flat, flat and −45 mm, clear diameters 32, 32, 43 and 43 mm, and indices after each surface of 1.5, 1, 1.5 and 1. The gap to the objective is 3 mm. H powers x with its cylinder axis along y. V powers y with its cylinder axis along x. Forward direct rays meet attachment → objective → film. Camera rays travel film → objective → attachment. [Adapter definition and reverse trace](../../src/core/ghost_adapter.inc) · [Forward assembly](../../src/core/ghost_optics.cpp) |
| Primary calibration | `camera_lens()` calls `fit_polynomial_lens_rcpp()`. `PolynomialLens::Fit` samples `RealisticCamera::TraceFilm<true>` on the spherical objective alone. Its local quadratic has ten terms in radial film position and the two rear-pupil coordinates, across 32 × 12 × 6 cells. It stores outgoing origin, direction and stop coordinates. The profile serializes the prescription, coefficient directory and pupil bounds. [R interface and serialization](../../R/camera_lens.R) · [Native fit and evaluator](../../src/core/polynomial_lens.cpp) |
| Primary runtime | `RealisticCamera::GenerateRay` samples the exit pupil, evaluates the objective, and calls `TraceLensesFromFilm` for fallback. It carries the actual **position and direction** through the gap into `reverse_adapter`, which traces each of the four converter surfaces. The Metal camera uses the same converter code. The primary quadratic can exploit rotational symmetry within the bare objective. The camera weights transmitted rays by the rear-pupil proposal and cos⁴. [CPU camera](../../src/core/camera.cpp) · [Metal camera](../../src/core/wavefront_camera.inc) |
| Ghost calibration and cache | `camera_lens(lens, ghosts = TRUE)` calls `fit_ghost_optics_rcpp()` to build a separate cache. `GhostOptics::FitOne` samples `GhostOptics::Trace` for the **whole optical train** and a specific pair of reflecting surfaces. Each local total-degree-three map has 35 basis terms in four inputs. A cylindrical assembly retains both entrance coordinates and both signed incident slopes, with 8 × 8 × 16 × 16 cells. It folds the two mirror symmetries. A bare spherical assembly can rotate a pupil point onto one axis. `Prepare` selects the cell and `Transfer` evaluates the local polynomial or traces an uncertain cell exactly. A saved H profile converted to V produced the same V ghost map as a fresh V fit. [Cache selection](../../R/lens_ghosts.R) · [Fit, trace and runtime](../../src/core/ghost_optics.cpp) |
| Ghost sensor and display | `GhostOptics::Render` projects the rear-plane hit and slopes onto the film, applies throughput, source radiance, projected pupil area and visibility, then deposits into four neighboring pixels. The R still and animation paths add the linear `lens_ghost_radiance` pass before tone mapping. The portrait example renders the same optical system with reflected light disabled and enabled. [Ghost accumulation](../../src/core/ghost_render.cpp) · [Still](../../R/post_process_scene.R) · [Animation](../../R/post_process_frame.R) · [Portrait example](../../inst/extdata/petzval-portrait/ghost-portrait.R) |

The reference uses millimetres, +z from scene to film, and slopes (dx/dz, dy/dz). Its +x and +y carry through the native camera coordinate conversion, which reverses z. With default camera flipping, a native output column increases toward **negative optical x** and a row toward **positive optical y**. The signed checks include both conventions. At a 40 mm gate of width W and height H, raster coordinates before conversion to one-based pixel centers are proportional to (½ − x/W, ½ + y/H). The contact sheet presents optical axes in conventional Cartesian orientation. [Sensor projection](../../src/core/ghost_render.cpp) · [Public-raster registration](registration.R)

`GetPhysicalExtent()` starts with output height/width, multiplies by 1.5 for H or divides by 1.5 for V, then computes the two gate dimensions at fixed diagonal. For the same physical **40 × 40 mm gate**, the square-pixel output width:height must therefore be 1:1 bare, 1.5:1 H, or 1:1.5 V. Multiplying a raw square-grid sensor position by diag(1.5,1) for H or diag(1,1.5) for V gives that display sampling. The public camera and ghosts already use this transform in the sensor mapping. Applying another stretch to their output would double the correction. Summed raw and display powers agreed within 1.4 × 10⁻¹⁵ in the saved direct checks. [Camera extent and ray generation](../../src/core/camera.cpp) · [Power conservation](results/display_flux.csv)

Bodonyi et al. describe the reduction to a single incidence angle for rotationally symmetric systems. Here the ghost implementation applies a rotational reduction only to the bare objective case. A fitted cylinder accepts independent signed slopes and folds mirrors. There is no interpolation of one radial solution around an arbitrary field azimuth for a fixed cylinder. The present local cubic and exact fallback are implementation-specific. [Bodonyi et al., sections 4.1–4.5](https://link.springer.com/article/10.1007/s00371-024-03625-7)

## Controlled measurements

The independent tracer solves sphere, cylinder and plane intersections, applies Snell’s law and specular reflection, and records stop crossings, sensor hits, ray masks and unpolarized Fresnel throughput. Finite targets generate a different incident direction at every sampled pupil point, including the sag of the first surface. Direct geometrical-camera comparisons use incident power without adding Fresnel losses to the primary camera. The per-ghost reference applies Fresnel on every visit. Glass uses one authored refractive index per surface. The first ghost pass uses the green 550 nm channel with zero coating thickness. The production-aperture repeat exercises all three renderer bands (610, 550 and 460 nm) and the original RGB bulb scene. This tests the authored nondispersive glass and uncoated surfaces. [Reference tracer](reference.cpp) · [Bench parameters and weighting](bench.R)

Fixed conditions were a 7 mm circular stop on all six configurations, focus 2.95 m, scene in metres, black background, ISO 100, no bloom or denoising, unclamped linear output and no tone mapping. The Petzval also ran at its production 19.7 mm stop. The film-to-rear spacing comes from the camera at the shooting stop. Its paraxial focusing probe depends slightly on aperture. The Petzval measures 52.38292 mm at 7 mm and 52.38030 mm at full aperture. The triplet measures 33.54539 mm at 7 mm. The primary point-spread display uses a common 0.0125 mm detail pitch. Main sensor-hit metrics use 0.125 mm per raw pixel. Public-image errors use that image’s actual pixel grid. The saved full-gate buffers precede the contact sheet crops. [Bench](bench.R) · [Direct measurements](direct.R) · [High-sampling plates](plates.R)

The matched tests use seed 27183 and disk samples at 4,096 and 16,384 rays, with all eight symmetries paired. The independent higher-density comparisons use a golden-angle disk. Field slopes include (0.123,0), (0,0.123), (0.093,0.093) and (0.173,0.0865), with both independent sign flips. H→V rotates the glass, source and pupil by R(x,y) = (−y,x), with the sensor fixed. The off-axis ghost light starts at (0.0523,−0.1041). The checks use off-grid slopes within the calibrated domain and both sides of the axes. They transform the full covariance, including the sign of Cxy under one mirror. Orientation is omitted where the normalized eigenvalue gap is ≤0.05. [Direct symmetry](results/direct_symmetry.csv) · [Ghost field sweep](results/field_ghosts.csv)

The table gives maxima over the relevant cases. Covariance error is the Frobenius norm of the difference divided by the reference norm. Flux is compared before shape normalization. Normalized L1 is the sum of absolute pixel differences after each PSF has unit mass. Sparse matrices contain integrated pixel powers. Public renderer radiances are multiplied by the physical area per raw pixel to measure integrated flux.

| Comparison | Centroid error, px | Relative covariance | Relative flux | Normalized L1 | Ray-mask mismatch |
|---|---:|---:|---:|---:|---:|
| Direct reference, rotate or mirror | 3.6 × 10⁻¹⁵ | 6.5 × 10⁻¹⁵ | 0 | 1.2 × 10⁻¹⁵ | 0 |
| Primary finite-point inverse shooting, native exact and hybrid vs independent | 0.000356 | 0.1714% | Shared weights | 0.0646% | 0 among solved rays |
| Ghost rotate or mirror, matched main light | 2.9 × 10⁻¹⁴ | 4.9 × 10⁻¹⁶ | 2.3 × 10⁻¹⁶ | 2.2 × 10⁻¹⁴ | 0 |
| Individual hybrid ghost vs independent, main light, ≥32 transmitted rays | 0.00620 | 0.0145% | 0.0144% | 2.43% | 0 |
| Individual hybrid ghost vs independent, additional field sweep | 0.00256 | 0.0336% | 0.0156% | 3.01% | 0 |
| Summed native exact ghost vs independent, public image | 0.00000161 | 0.0000098% | 0.0000072% | 0.000352% | Per-ray checks above |
| Summed hybrid ghost vs independent, public image | 0.000517 | 0.00127% | 0.000479% | 0.0524% | Per-ray checks above |

The primary inverse test holds the rear-plane crossing fixed and solves for the film position that reaches the same finite physical source. Every valid reference ray in that test converged. The regular independent reverse-pupil grid also includes blocked rays, and gave zero changed masks at either sample count. The targeted critical-angle test below is a separate result. [Primary PSFs](results/primary_psf.csv) · [Reciprocity](results/reciprocity.csv) · [Reverse grid](results/primary_cache.csv)

The public CPU finite-emitter test measures flux independently. It integrates a sphere’s solid angle at each pupil sample, applies projected entrance area and bins into the same signed pixel boxes as the renderer. Central 1,024-sample-per-pixel exact renders differed from this reference by at most 0.199 px in centroid and 1.43% in flux. Individual undersampled images have much larger shape noise, up to 37.1% L1. For the off-axis H triplet, repeating at 8,192 instead of 512 samples/pixel reduced the centroid error from 0.0592 to 0.0101 px, flux error from 14.87% to 0.19%, relative covariance error from 19.34% to 2.93%, and L1 from 11.84% to 2.03%. Same-seed CPU exact vs hybrid across the 30 renders differed by at most 0.368% L1 and 0.141% flux. The hardware Metal repeat covers all six cameras with exact and hybrid primaries. At 1,024 samples/pixel, CPU/Metal image maxima were 0.0943 px centroid, 1.83% covariance, 1.52% flux and 15.14% L1 with the two backend samplers. The deterministic ray-level primary comparisons instrument the CPU path. [Absolute primary flux and shapes](results/finite.csv) · [Image convergence](results/image_convergence.csv) · [Matched CPU renders](results/public_fit.csv) · [Metal](results/metal.csv)

### Ghosts and surface order

With the adapter, the Petzval has twelve surfaces including the iris at surface 8. Its eleven refracting surfaces give 55 two-reflection pairs. Bare Petzval has 21 pairs. Triplet has 45 pairs with the adapter and 15 without. Surface IDs are one-based in scene-to-film order. A minus sign means a reflection. The visit log includes one axial and one field sample for every pair and tested stop, including partial paths. All 367 axial traversals and all 282 transmitted field traversals matched the expected sequence. The remaining sampled field paths were intercepted. [Complete observed visit sequences](results/surface_sequences.csv)

| Petzval V, 19.7 mm | Actual forward traversal |
|---|---|
| Streak, pair 3, reflections at 3 then 2 | 1 2 **−3 −2** 3 4 5 6 7 8 9 10 11 12 |
| Broad ghost, pair 45, reflections at 11 then 10 | 1 2 3 4 5 6 7 8 9 10 **−11 −10** 11 12 |

A ridge fit to the brightest cross-section in 80 longitudinal slices gives 0.26° H and 90.26° V for the sum, and 0.51° H and 90.51° V for isolated pair 3. Independently, the covariance of pair 3 gives q = 31.06 H and 0.0322 V. Broad pair 45 gives 1.713 H and 0.584 V with principal angles 4.67° and −85.33°. The source rotates with the attachment. The photos and ridge measurement use the same scale and exposure for H and V. [Ridge angles](results/streak.csv) · [Individual ghost shapes and flux](results/ghost_shapes.csv)

The main ghost comparison includes 30,064,640 path/pupil evaluations per native method over the two sample counts, transforms and stops. These include repeated and symmetry-related samples. The hybrid reports 893,100 transmitted fitted evaluations. The rest include exact fallback and blocked rays. The fit stores a scalar maximum stop radius and maximum relative glass radius, so its signed aperture x/y cannot be recovered. Independent signed stop positions rotate within 1.1 × 10⁻¹² mm for the ghosts. The approximate stop-radius and glass-radius errors reached 1.39 mm and 0.109 of clear radius on passing rays. These internal approximations matter when interpreting the zero observed clipping mismatches. The runtime uses the stored cell errors to trigger exact tracing near clip boundaries. [Per-ray hit, throughput and radius errors](results/ghost_reference.csv) · [Signed stop symmetry](results/stop_symmetry.csv)

The public flare pass also ran with a 0.04° diameter directional disk on black. A 65,536-sample, 1 km point-source repeat enables a deterministic all-path comparison with the renderer’s actual bilinear placement and edge clipping. At the production stop, the disk’s input RGB (1, 0.65, 0.25) was recovered to the precision of the stored float colors. The original finite RGB emitters were tested separately above. [Disk-source comparison](results/disk_rgb.csv) · [Absolute sensor registration](results/registration.csv)

### Smallest failing case

Use a vertical converter, Cooke triplet, focus 2.95 m and 7 mm stop. Specify one film point **(−1.42465176433325, −16.7306914431602) mm** and one rear-vertex-plane point **(0.737866530936441, −7.19802757380522) mm**. Both objective paths transmit. At the objective’s front vertex plane, the fitted state differs from the native exact state by about 0.00079 mm in y and 0.0000188 in y slope. Replaying each boundary state through each converter implementation isolates the error.

| Objective exit supplied to converter | Final surface cos² θ transmitted | Independent converter | Native converter |
|---|---:|---|---|
| Independent double surface trace | −0.000047364 | Total internal reflection | Total internal reflection |
| Native exact surface trace | −0.000053037 | Total internal reflection | Total internal reflection |
| Native objective polynomial | +0.000053600 | Transmits | Transmits |

The decisive interface is **surface 1**, the last powered converter surface encountered by an outgoing camera ray. The first approximation is the upstream quadratic. The converter magnifies that error near grazing transmission, where the direction is sensitive to the incident angle. The regular sampling pass also found a neighboring transmitted ray with a 0.000744 unit-direction difference after the adapter. Bisection around that ray located the one-ray mismatch. This targeted search gives no frequency estimate for production scenes. [Exact inputs and comparisons](results/edge_reference.csv) · [Boundary-state substitution](results/boundary.csv) · [Neighboring ray](results/edge_ray.csv) · [Failing test output](results/regression.log)

## Pass criteria and reproducibility

The repository’s bare-primary test budgets are 5 × 10⁻⁶ m position, 6 × 10⁻⁵ unit-direction error and zero transmission mismatches. The ghost fitter validates local cells at 0.04 mm position, 0.0005 slope and 4% RGB throughput plus 10⁻⁸. These are cell acceptance limits. For the audit, matched exact symmetries require zero changed masks and errors below 10⁻⁸ in the listed pixel, relative or stop-mm units. The deterministic public ghost check uses 0.01 px centroid, 0.1% covariance/shape and 0.01% flux as subpixel and integrated-image budgets. The matched primary PSF check has a 0.2% covariance budget to allow float inverse-shooting error in the compact focus spots. The projection check allows 1.2% residual squeeze for the nominal finite-focus optics. Public stochastic comparisons report measured errors and sampling convergence. [Existing primary tests](../../tests/testthat/test-polynomial-lens.R) · [Audit assertions](test-results.R) · [Results](results/checks.log)

The checkout was based on **afe2c6975ae4510d6f714409ab8120bf184e6bf0**, with the existing uncommitted lens implementation. A base-commit checkout alone omits those optics. The file hashes identify the tested working-tree inputs and harness. The run used rayrender 0.43.2, R 4.6.0, Apple clang 17 and arm64 macOS 15.8.3. The build script copies the package to a separate directory, adds a private probe and surface-visit recorder there, and builds that copy. In the regular package, the two tests requiring the private probe skip. In the audit build, the new regression file had nine passing assertions and one failure at the triplet critical angle. Existing polynomial-lens, lens-ghosts and anamorphic-flare test files passed their enabled checks. Two CRAN-guarded hardware tests skipped in that run. The separate Metal images verify actual hardware use. [Source hashes](results/source.sha256) · [Build environment](results/environment.txt) · [Existing suite results](results/existing-tests.log)

Run from the repository root with the package’s build dependencies, Rcpp, Matrix, testthat, rsync and Python 3 installed. The following commands reproduce the audit in a fresh work directory. The observed run used /private/tmp/rayrender-rotation-audit for the build and cache, and an equivalent Makevars file containing the single line shown below. The metal step requires Metal hardware. The final command deliberately exits with status 1 on the tested revision.

```sh
work=$(mktemp -d /private/tmp/rayrender-optics.XXXXXX)
printf 'CCACHE =\n' > "$work/Makevars"
export R_MAKEVARS_USER="$work/Makevars" MAKEFLAGS=-j8
export R_LIBS="$work/lib" OPTICS_AUDIT_CACHE="$work/profiles"
sh tools/optics-audit/build.sh "$work"
Rscript --vanilla -e 'source("tools/optics-audit/bench.R"); for(b in c("triplet","petzval")) for(a in c("none","horizontal","vertical")) print(make_profile(b,a))'
for task in direct primary-psf ghosts fields paths registration render finite repeat portrait garland extreme plates sheet metal summary; do
  Rscript --vanilla "tools/optics-audit/$task.R" || exit 1
done
Rscript --vanilla -e 'testthat::test_file("tools/optics-audit/test-results.R",reporter="summary",stop_on_failure=TRUE)' > tools/optics-audit/results/checks.log 2>&1
Rscript --vanilla -e 'library(rayrender); for(f in c("test-polynomial-lens.R","test-lens-ghosts.R")) testthat::test_file(file.path("tests/testthat",f),package="rayrender",reporter="summary",stop_on_failure=TRUE)' > tools/optics-audit/results/existing-tests.log 2>&1
Rscript --vanilla -e 'library(rayrender); testthat::test_file("tests/testthat/test-anamorphic-rotation.R",package="rayrender",reporter="summary",stop_on_failure=TRUE)' > tools/optics-audit/results/regression.log 2>&1
```

Use `readRDS()` for the retained floating-point images. Each `direct-*.rds` contains full-gate raw and desqueezed point-source controls. Each `matched-*.rds` holds the inverse-shot exact and hybrid primary PSFs. Each `ghost-*.rds` contains raw and desqueezed maps for every pair plus their sum, independently for the reference, native exact trace and hybrid evaluator. `render-*.rds` holds the public primary, disk-direct and isolated disk-ghost buffers. `finite-*.rds` and `registered-*.rds` contain the independent absolute-radiance references on the renderer’s pixel grids. `plates-linear.rds` supplies the high-density contact sheet. The JPEGs are viewing copies. [Results directory](results/)

## Swapping the objective and the vertical converter

For the rear-mount experiment the light meets the Petzval, the same 3 mm air gap, then the converter. Each group retains its own orientation, curvatures and internal spacings. The outer vertices, object and original sensor position stay fixed for the initial swap. The refocused cases move only the sensor, minimizing the intensity-weighted mean squared spot radius of the on-axis 2.95 m subject on the **raw film**. All four configurations use the same 19.7 mm circular stop. The common 1.5× vertical display stretch makes the change in projection visible. [Comparison plate](results/group-order.jpg) · [Linear buffers](results/group-order-linear.rds)

| Arrangement | Sensor gap after last surface | Subject RMS blur radius on film | Raw x/y magnification | 9 m point width/height after display stretch |
|---|---:|---:|---:|---:|
| Front converter, current sensor | 52.38 mm | 0.141 mm | 1.490 | 0.477 |
| Front converter, best RMS focus | 51.29 mm | 0.089 mm | 1.490 | 0.352 |
| Rear converter, same sensor | 52.38 mm | 2.460 mm | 1.020 | 2.860 |
| Rear converter, best RMS focus | 34.20 mm | 1.920 mm | 0.960 | 0.554 |

With the converter in front, the sensor distances giving minimum horizontal and vertical spread for the same subject are 52.18 and 50.44 mm. With the converter behind, these become 19.31 and 68.75 mm. The separated focal planes explain why moving the sensor recovers only part of the sharpness. The reflected-light comparison uses the same off-axis directional light, authored uncoated glass and all 55 surface pairs. The reflection between the converter’s two inner flat faces has a long-axis angle of −89.9° in front, −1.1° behind at the original sensor, and +0.3° behind at best RMS focus. These angles describe that individual ghost. The full flare combines the other 54 paths as well. [Focus](results/group-order-focus.csv) · [Projection](results/group-order-projection.csv) · [Points](results/group-order.csv) · [Per-path ghosts](results/group-order-ghosts.csv)

Run `Rscript --vanilla tools/optics-audit/group-order.R` from the repository root. The standalone experiment uses the independent surface tracer for both arrangements and the measured sensor gap of the production portrait camera. The optical images are geometric point-source responses. The garland panel uses the center of the cool bulb. Direct measurements repeat at 65,536 and 262,144 pupil rays. Ghosts use 262,144 rays per path. [Reproduction script](group-order.R)
