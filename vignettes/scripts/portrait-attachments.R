# Shared optical settings for the portrait renders and their diagrams.
adapters = list(
  far = NULL,
  closeup = lens_adapter_closeup(.21),
  split = lens_adapter_split(.21, offset = -12, distance = 200),
  strip = lens_adapter_strip(.21, width = 35, angle = 25, distance = 175),
  halo = lens_adapter_halo(.35, diameter = 35, distance = 140),
  cylinder = lens_adapter_cylinder(.6, 45),
  near = NULL,
  wide = lens_adapter_afocal(.7),
  tele = lens_adapter_afocal(1.4),
  horizontal = lens_adapter_anamorphic("horizontal"),
  vertical = lens_adapter_anamorphic("vertical"),
  biprism = lens_adapter_prism(2, 3),
  triprism = lens_adapter_prism(3, 4, 30),
  five = lens_adapter_prism(5, 5, 18),
  singlet = lens_adapter_glass(front_radius = 950),
  window = lens_adapter_glass(front_radius = Inf),
  glass_prism = lens_adapter_glass_prism(facets = 3, face_angle = 8, angle = 30)
)
labels = c(
  "Bare Petzval / far focus",
  "Full close-up / +0.21 D",
  "Split field / +0.21 D",
  "Strip / 35 mm",
  "Clear center / 35 mm",
  "Cylinder / 45°",
  "Bare Petzval / near focus",
  "Wide converter / 0.7×",
  "Tele converter / 1.4×",
  "Horizontal squeeze / 1.5×",
  "Vertical squeeze / 1.5×",
  "Two ideal facets / 3°",
  "Three ideal facets / 4°",
  "Five ideal facets / 5°",
  "Glass singlet / R = 950 mm",
  "Plane glass window / 8 mm",
  "Three glass facets / 8° face tilt"
)
