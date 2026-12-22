# save_test_png = function(code, path) {
#   code
#   path
# }

compare_image = function(path1, path2) {
	image1 = png::readPNG(path1)
	image2 = png::readPNG(path2)
	return(identical(image1, image2))
}

run_tests = function(func, argument_grid, plot_prefix = "", ...) {
	stopifnot(inherits(argument_grid, "data.frame"))

	indices = seq_len(nrow(argument_grid))
	shard = getOption("rayrender.coverage.shard", 0L)
	manifest = Sys.getenv("RAYRENDER_COVERAGE_MANIFEST")
	if (shard > 0L) {
		# The main shard keeps the last case in each grid. Every case resets
		# the seed, so the remaining suite starts from the usual RNG state.
		indices = indices[(nrow(argument_grid) - indices) %% 3L == shard - 1L]
		cat(sprintf("grid\t%s\t%d\n", plot_prefix, nrow(argument_grid)),
		    file = manifest, append = TRUE)
	}
	for (i in indices) {
		set.seed(123)
		args = unlist(argument_grid[i, ], recursive = FALSE)
		# test_filename = paste0(sprintf("%s-%s", substr(names(args),1,5), args),collapse="_")
		# test_filename = sprintf("%s_test%i.png",
		#                         plot_prefix , i)
		# path = tempfile(fileext = ".png")

		args = append(args, ...)
		args = append(
			args,
			list(
				interactive = FALSE,
				verbose = FALSE,
				preview = FALSE,
				progress = FALSE
			)
		)
		# args = append(args, list(filename = path))
		do.call(func, args = args) |>
			expect_no_error()
		if (shard > 0L) {
			cat(sprintf("case\t%s\t%d\n", plot_prefix, i),
			    file = manifest, append = TRUE)
		}
		# expect_snapshot_file(name = test_filename, compare = compare_image)
	}
}

test_that("render_scene basic options", {
	skip_on_cran()

	scene1 = generate_ground(
		depth = -0.5,
		material = diffuse(color = "white", checkercolor = "darkgreen")
	) |>
		add_object(sphere(
			x = 0,
			y = 0,
			z = 0,
			radius = 0.5,
			material = diffuse(color = c(1, 0, 1))
		)) |>
		add_object(cube(x = 1.1, y = 0, z = 0, material = diffuse(noise = 3))) |>
		add_object(cylinder(
			x = -1.1,
			y = 0,
			z = 0,
			radius = 0.5,
			material = metal(color = "gold", fuzz = 0.02)
		)) |>
		add_object(ellipsoid(
			x = -1.1,
			y = 1.5,
			a = 0.5,
			b = 0.75,
			c = 0.5,
			material = microfacet(
				roughness = 0.1,
				eta = c(0.216, 0.42833, 1.3184),
				kappa = c(3.239, 2.4599, 1.8661)
			)
		)) |>
		add_object(cone(
			start = c(0, 0.7, 0),
			end = c(0, 2.1, 0),
			radius = 0.5,
			material = glossy(
				color = "green",
				gradient_point_start = c(0, 0.7, 0),
				gradient_point_end = c(0, 2.1, 0),
				gradient_color = "red"
			)
		)) |>
		add_object(pig(y = 0.5, x = 1, scale = 0.3, angle = c(0, -70, 0))) |>
		add_object(sphere(
			x = 10,
			y = 5,
			z = 10,
			radius = 2,
			material = light(intensity = 40)
		)) |>
		add_object(sphere(
			x = -0.4,
			y = 2,
			z = -3,
			radius = 0.02,
			material = light(intensity = 10000)
		))

	render_args_basic = expand.grid(
		width = list(50, 100),
		height = list(50, 100),
		clamp_value = list(Inf, 10),
		denoise = list(TRUE, FALSE),
		parallel = list(TRUE, FALSE)
	)

	run_tests(
		"render_scene",
		render_args_basic,
		plot_prefix = "basic",
		list(
			scene = scene1,
			lookat = c(0, 1, 0),
			plot_scene = FALSE,
			samples = 16,
			ortho_dimensions = c(3, 3)
		)
	)

	render_args_camera_info = expand.grid(
		lookfrom = list(c(0, 1, 10), c(-10, 1, 10)),
		lookat = list(c(0, 0, 0), c(0, 0.75, 0)),
		camera_up = list(c(0, 1, 0), c(1, 1, 0)),
		focal_distance = list(NULL, 5),
		fov = list(0, 40, 360)
	)

	run_tests(
		"render_scene",
		render_args_camera_info,
		plot_prefix = "cam_info",
		list(
			scene = scene1,
			plot_scene = FALSE,
			samples = 16,
			ortho_dimensions = c(3, 3)
		)
	)

	render_args_post_processing_info = expand.grid(
		bloom = list(FALSE, 10),
		clamp_value = list(Inf, 10),
		tonemap = list("raw", "reinhard", "uncharted", "hbd")
	)

	run_tests(
		"render_scene",
		render_args_post_processing_info,
		plot_prefix = "post",
		list(
			scene = scene1,
			lookat = c(0, 1, 0),
			plot_scene = FALSE,
			samples = 16,
			ortho_dimensions = c(3, 3)
		)
	)

	render_args_debug = expand.grid(
		debug_channel = list(
			"none",
			"depth",
			"normals",
			"uv",
			"variance",
			"dpdu",
			"dpdv",
			"color"
		),
		plot_scene = list(TRUE, FALSE)
	)

	run_tests(
		"render_scene",
		render_args_debug,
		plot_prefix = "debug",
		list(
			scene = scene1,
			lookat = c(0, 1, 0),
			samples = 16,
			ortho_dimensions = c(3, 3)
		)
	)

	render_sampling_args = expand.grid(
		samples = list(1, 16),
		sample_method = list("sobol", "sobol_blue", "random", "stratified"),
		min_variance = list(0, 1e-5),
		min_adaptive_size = list(1, 11),
		ambient = list(TRUE, FALSE)
	)

	run_tests(
		"render_scene",
		render_sampling_args,
		plot_prefix = "sampling",
		list(
			scene = scene1,
			lookat = c(0, 1, 0),
			plot_scene = FALSE,
			width = 200,
			height = 200
		)
	)

	render_termination_args = expand.grid(
		max_depth = list(NA, 10, 100),
		roulette_active_depth = list(100, 10, 3)
	)

	run_tests(
		"render_scene",
		render_termination_args,
		plot_prefix = "termination",
		list(
			scene = scene1,
			lookat = c(0, 1, 0),
			plot_scene = FALSE,
			samples = 16,
			width = 200,
			height = 200
		)
	)

	render_realistic_camera_args = expand.grid(
		camera_description_file = list("telephoto", "50mm", "wide", "fisheye"),
		aperture = list(1, 10),
		camera_scale = list(1, 3),
		film_size = list(22, 40)
	)
	#Only include a few examples of 40mm film
	render_realistic_camera_args = render_realistic_camera_args[
		c(1, 4:8, 16, 25, 30),
	]

	run_tests(
		"render_scene",
		render_realistic_camera_args,
		plot_prefix = "real_cam",
		list(
			scene = scene1,
			lookat = c(0, 1, 0),
			plot_scene = FALSE,
			samples = 16,
			iso = 10000,
			width = 200,
			height = 200
		)
	)

	if (getOption("rayrender.coverage.shard", 0L) <= 1L) {
		expect_error(render_scene(
			scene1,
			lookat = c(0, 0.5, 0),
			width = 3,
			bloom = TRUE
		))
		expect_error(render_scene(
			scene1,
			lookat = c(0, 0.5, 0),
			height = 3,
			bloom = TRUE
		))
		manifest = Sys.getenv("RAYRENDER_COVERAGE_MANIFEST")
		if (nzchar(manifest)) {
			cat("once\tbloom_dimensions\t2\n", file = manifest, append = TRUE)
		}
	}
})

test_that("post_process_scene applies preview exposure adjustment", {
	rgb_mat = list(
		r = matrix(0.1, 2, 2),
		g = matrix(0.2, 2, 2),
		b = matrix(0.3, 2, 2)
	)
	base = post_process_scene(
		rgb_mat,
		iso = 1,
		use_iso = FALSE,
		tonemap = "raw",
		debug_channel = "none",
		filename = NA,
		plot_scene = FALSE,
		bloom = FALSE,
		exposure_adjustment = 1
	)
	adjusted = post_process_scene(
		rgb_mat,
		iso = 1,
		use_iso = FALSE,
		tonemap = "raw",
		debug_channel = "none",
		filename = NA,
		plot_scene = FALSE,
		bloom = FALSE,
		exposure_adjustment = 2
	)
	expect_equal(adjusted[, , 1:3], base[, , 1:3] * 2)
})

test_that("render_scene accepts rayvertex ray_mesh scenes", {
	skip_on_cran()
	testthat::skip_if_not_installed("rayvertex")

	mesh = rayvertex::construct_mesh(
		indices = matrix(c(0L, 1L, 2L), ncol = 3),
		vertices = matrix(
			c(0, 0, 0, 1, 0, 0, 0, 1, 0),
			ncol = 3,
			byrow = TRUE
		)
	)
	scene = rayvertex::scene_from_list(list(mesh))

	expect_no_error(render_scene(
		scene,
		width = 8,
		height = 8,
		samples = 1,
		parallel = FALSE,
		preview = FALSE,
		plot_scene = FALSE,
		progress = FALSE,
		denoise = FALSE
	))

	expect_false(raymesh_model(scene)$shape_info[[1]]$shape_properties$override_material)
	expect_true(raymesh_model(scene, material = diffuse())$shape_info[[1]]$shape_properties$override_material)
	expect_true(raymesh_model(scene, override_material = TRUE)$shape_info[[1]]$shape_properties$override_material)
	expect_false(raymesh_model(
		scene,
		material = diffuse(),
		override_material = FALSE
	)$shape_info[[1]]$shape_properties$override_material)
})


test_that("Test debug channels", {
	set.seed(1)
	debug_channels = c(
		"depth",
		"normals",
		"uv",
		"dpdu",
		"dpdv",
		"color",
		"position",
		"direction",
		"time",
		"shape",
		"bounces",
		"camera",
		"material"
	)
	# Compare the decoded PNG to the numerical render. Tempfile suffixes
	# change every run and shape/material IDs can differ between processes.
	out = withr::local_tempdir()
	scale_channel = function(x) {
		limits = range(x, finite = TRUE)
		if (diff(limits) == 0) return(x * 0)
		(x - limits[1]) / diff(limits)
	}
	for (channel in debug_channels) {
		for (depth in 1:6) {
			label = paste(channel, depth, sep = "-")
			path = file.path(out, paste0(label, ".png"))
			image = generate_cornell() |>
				render_scene(
					samples = 1,
					preview = FALSE,
					plot_scene = FALSE,
					width = 64, height = 64, parallel = FALSE,
					max_depth = depth,
					debug_channel = channel,
					filename = path
				)
			pixels = png::readPNG(path)
			expect_identical(dim(pixels), dim(image), info = label)
			expect_true(all(is.finite(pixels)), info = label)
			expect_gt(diff(range(pixels)), 0, label = label)
			# Derive display values independently of the post-processing code.
			linear = switch(channel,
				depth = , time = , bounces = scale_channel(image),
				position = , shape = apply(image, 3, scale_channel),
				direction = (image + 1) / 2,
				image
			)
			dim(linear) = dim(pixels)
			linear[is.na(linear)] = 0
			linear = rayimage::render_convert_colorspace(linear, to_mats = rayimage::CS_SRGB)
			linear = pmin(pmax(as.array(linear), 0), 1)
			expected = ifelse(linear <= 0.0031308, 12.92 * linear,
				1.055 * linear^(1 / 2.4) - 0.055)
			if (length(dim(pixels)) == 3L && dim(pixels)[3] == 4L) {
				expected[,, 4] = linear[,, 4]
			}
			expect_lt(max(abs(pixels - expected)), 1 / 255, label = label)
		}
	}
})

test_that("constant and missing debug channels write finite PNGs", {
	path = withr::local_tempfile(fileext = ".png")
	constant = matrix(7, 2, 2)
	for (channel in c("depth", "time", "shape", "position")) {
		raw = post_process_scene(
			list(r = constant, g = constant, b = constant),
			iso = 1, use_iso = FALSE, tonemap = "raw", debug_channel = channel,
			filename = path, plot_scene = FALSE, bloom = FALSE
		)
		expect_true(all(raw == 7))
		expect_true(all(png::readPNG(path) == 0))
	}
	missing = matrix(Inf, 2, 2)
	raw = post_process_scene(
		list(r = missing, g = missing, b = missing),
		iso = 1, use_iso = FALSE, tonemap = "raw", debug_channel = "depth",
		filename = path, plot_scene = FALSE, bloom = FALSE
	)
	expect_true(all(is.na(raw)))
	expect_true(all(png::readPNG(path) == 0))
	frame = post_process_frame(
		list(r = missing, g = missing, b = missing),
		debug_channel = 1, filename = path, tonemap = "raw", plot_scene = FALSE
	)
	expect_true(all(is.na(frame)))
	expect_true(all(png::readPNG(path) == 0))
	for (channel in c("dpdu", "dpdv")) {
		raw = post_process_scene(
			list(r = missing, g = constant, b = constant),
			iso = 1, use_iso = FALSE, tonemap = "raw", debug_channel = channel,
			filename = path, plot_scene = FALSE, bloom = FALSE
		)
		expect_true(all(is.finite(raw)))
		expect_true(all(png::readPNG(path)[,, 1] == 0))
	}
})
