# Raytracer

A C++17 Monte Carlo path tracer rendering a random sphere scene with physically-based materials.

## Features
- **Lambertian** (diffuse), **Metal** (reflective, configurable fuzz), **Dielectric** (glass with Fresnel)
- **Anti-aliasing** via multi-sample per pixel
- **Depth of field** (configurable aperture + focus distance)
- **Soft shadows** from environment lighting
- **Multi-threaded** — uses all available CPU cores
- Outputs **PPM** format (open with GIMP, IrfanView, or convert with ImageMagick)

## Build & Run

```bash
# Compile
g++ -O2 -std=c++17 -o raytracer main.cpp

# Render (800×450, 64 samples/pixel) → scene.ppm
./raytracer > scene.ppm

# High-res (1920×1080, 500 spp) — slower but beautiful
./raytracer 1920 1080 500 > hires.ppm
```

## Convert PPM → PNG (requires ImageMagick)
```bash
convert scene.ppm scene.png
```

## Architecture
- `Vec3` — 3D vector math (no external deps)
- `Ray`, `HitRec` — core ray/intersection structs
- `Material` — abstract scatter interface (Lambertian / Metal / Dielectric)
- `Sphere`, `HittableList` — scene geometry
- `Camera` — perspective + DoF
- `ray_color()` — recursive path tracing (Russian roulette at `MAX_DEPTH`)
- `random_scene()` — generates the classic "many spheres" scene
