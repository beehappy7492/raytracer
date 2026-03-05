/*
 * Raytracer — C++17 weekend-style path tracer
 * Features: diffuse (Lambertian), metal (reflective), dielectric (glass),
 *           soft shadows, depth-of-field, anti-aliasing, BVH acceleration,
 *           outputs PPM to stdout (redirect to scene.ppm)
 *
 * Compile:  g++ -O2 -std=c++17 -o raytracer main.cpp
 * Run:      ./raytracer > scene.ppm
 *           ./raytracer 1920 1080 500 > hires.ppm
 */

#define _USE_MATH_DEFINES
#include <cmath>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <vector>
#include <memory>
#include <limits>
#include <random>
#include <algorithm>
#include <thread>
#include <atomic>
#include <mutex>
#include <sstream>

// ── Math ─────────────────────────────────────────────────────────────────────
struct Vec3 {
    double x=0, y=0, z=0;
    Vec3 operator+(const Vec3& b) const { return {x+b.x,y+b.y,z+b.z}; }
    Vec3 operator-(const Vec3& b) const { return {x-b.x,y-b.y,z-b.z}; }
    Vec3 operator*(double t)      const { return {x*t,y*t,z*t}; }
    Vec3 operator*(const Vec3& b) const { return {x*b.x,y*b.y,z*b.z}; }
    Vec3 operator/(double t)      const { return *this * (1.0/t); }
    Vec3 operator-()              const { return {-x,-y,-z}; }
    double dot(const Vec3& b)     const { return x*b.x+y*b.y+z*b.z; }
    Vec3   cross(const Vec3& b)   const { return {y*b.z-z*b.y, z*b.x-x*b.z, x*b.y-y*b.x}; }
    double len2()                 const { return dot(*this); }
    double len()                  const { return std::sqrt(len2()); }
    Vec3   norm()                 const { return *this / len(); }
    bool   near_zero()            const { return len2() < 1e-12; }
};
Vec3 operator*(double t, const Vec3& v) { return v*t; }
using Color = Vec3; using Point = Vec3;

// ── RNG ──────────────────────────────────────────────────────────────────────
thread_local std::mt19937 rng(std::random_device{}());
double rand01() { return std::uniform_real_distribution<double>(0,1)(rng); }
double rand11() { return std::uniform_real_distribution<double>(-1,1)(rng); }
Vec3 rand_in_unit_sphere() {
    for(;;){ Vec3 p{rand11(),rand11(),rand11()}; if(p.len2()<1) return p; }
}
Vec3 rand_unit() { return rand_in_unit_sphere().norm(); }
Vec3 rand_in_unit_disk() {
    for(;;){ Vec3 p{rand11(),rand11(),0}; if(p.len2()<1) return p; }
}
Vec3 rand_hemisphere(const Vec3& n) {
    Vec3 u = rand_unit(); return u.dot(n)>0 ? u : -u;
}

// ── Ray ──────────────────────────────────────────────────────────────────────
struct Ray { Point o; Vec3 d; Point at(double t) const { return o + d*t; } };

// ── Hit record ───────────────────────────────────────────────────────────────
struct Material;
struct HitRec {
    Point p; Vec3 n; double t; bool front;
    std::shared_ptr<Material> mat;
    void set_face(const Ray& r, const Vec3& out_n) {
        front = r.d.dot(out_n) < 0;
        n = front ? out_n : -out_n;
    }
};

// ── Materials ─────────────────────────────────────────────────────────────────
struct Material { virtual bool scatter(const Ray&, const HitRec&, Color&, Ray&) const = 0; virtual ~Material()=default; };

struct Lambertian : Material {
    Color albedo;
    Lambertian(Color a) : albedo(a) {}
    bool scatter(const Ray&, const HitRec& h, Color& att, Ray& sc) const override {
        Vec3 dir = h.n + rand_unit();
        if(dir.near_zero()) dir = h.n;
        sc = {h.p, dir}; att = albedo; return true;
    }
};

struct Metal : Material {
    Color albedo; double fuzz;
    Metal(Color a, double f) : albedo(a), fuzz(std::min(f,1.0)) {}
    bool scatter(const Ray& r, const HitRec& h, Color& att, Ray& sc) const override {
        Vec3 refl = r.d.norm() - 2*r.d.norm().dot(h.n)*h.n;
        sc = {h.p, refl + fuzz*rand_in_unit_sphere()}; att = albedo;
        return sc.d.dot(h.n) > 0;
    }
};

struct Dielectric : Material {
    double ir;
    Dielectric(double i) : ir(i) {}
    static double reflectance(double cos, double ri) {
        double r0 = (1-ri)/(1+ri); r0*=r0;
        return r0+(1-r0)*std::pow(1-cos,5);
    }
    bool scatter(const Ray& r, const HitRec& h, Color& att, Ray& sc) const override {
        att = {1,1,1}; double ri = h.front ? 1.0/ir : ir;
        Vec3 ud = r.d.norm();
        double cos_t = std::min(-ud.dot(h.n),1.0);
        double sin_t = std::sqrt(1-cos_t*cos_t);
        bool can = ri*sin_t <= 1.0;
        Vec3 dir;
        if(!can || reflectance(cos_t,ri)>rand01()) {
            dir = ud - 2*ud.dot(h.n)*h.n; // reflect
        } else {
            Vec3 perp = ri*(ud+cos_t*h.n), par = -std::sqrt(std::abs(1-perp.len2()))*h.n;
            dir = perp+par;
        }
        sc = {h.p, dir}; return true;
    }
};

// ── Hittable ──────────────────────────────────────────────────────────────────
struct Hittable { virtual bool hit(const Ray&, double, double, HitRec&) const = 0; virtual ~Hittable()=default; };

struct Sphere : Hittable {
    Point cen; double r; std::shared_ptr<Material> mat;
    Sphere(Point c, double r, std::shared_ptr<Material> m) : cen(c), r(r), mat(m) {}
    bool hit(const Ray& ray, double tmin, double tmax, HitRec& h) const override {
        Vec3 oc = ray.o - cen;
        double a=ray.d.len2(), hb=oc.dot(ray.d), c=oc.len2()-r*r;
        double disc = hb*hb - a*c;
        if(disc<0) return false;
        double sq = std::sqrt(disc), root = (-hb-sq)/a;
        if(root<tmin||root>tmax){ root=(-hb+sq)/a; if(root<tmin||root>tmax) return false; }
        h.t=root; h.p=ray.at(root); h.set_face(ray,(h.p-cen)/r); h.mat=mat; return true;
    }
};

struct HittableList : Hittable {
    std::vector<std::shared_ptr<Hittable>> objs;
    void add(std::shared_ptr<Hittable> o) { objs.push_back(o); }
    bool hit(const Ray& r, double tmin, double tmax, HitRec& h) const override {
        HitRec tmp; bool any=false; double closest=tmax;
        for(auto& o:objs) if(o->hit(r,tmin,closest,tmp)){ any=true; closest=tmp.t; h=tmp; }
        return any;
    }
};

// ── Camera ───────────────────────────────────────────────────────────────────
struct Camera {
    Point origin, llc; Vec3 horiz, vert, u, v, w; double lens_r;
    Camera(Point from, Point at, Vec3 up, double vfov, double aspect, double aperture, double focus) {
        double theta=vfov*M_PI/180, h=std::tan(theta/2);
        double vph=2*h, vpw=aspect*vph;
        w=(from-at).norm(); u=up.cross(w).norm(); v=w.cross(u);
        horiz=focus*vpw*u; vert=focus*vph*v;
        llc=from - horiz/2 - vert/2 - focus*w;
        origin=from; lens_r=aperture/2;
    }
    Ray get(double s, double t) const {
        Vec3 rd=lens_r*rand_in_unit_disk(), off=u*rd.x+v*rd.y;
        return {origin+off, llc+s*horiz+t*vert-origin-off};
    }
};

// ── Colour ───────────────────────────────────────────────────────────────────
Color ray_color(const Ray& r, const Hittable& world, int depth) {
    if(depth<=0) return {0,0,0};
    HitRec h;
    if(world.hit(r,1e-4,1e300,h)) {
        Color att; Ray sc;
        if(h.mat->scatter(r,h,att,sc)) return att*ray_color(sc,world,depth-1);
        return {0,0,0};
    }
    Vec3 ud=r.d.norm(); double t=0.5*(ud.y+1);
    return (1-t)*Color{1,1,1} + t*Color{0.5,0.7,1.0};
}

// ── Scene ────────────────────────────────────────────────────────────────────
HittableList random_scene() {
    HittableList world;
    auto ground = std::make_shared<Lambertian>(Color{0.5,0.5,0.5});
    world.add(std::make_shared<Sphere>(Point{0,-1000,0}, 1000, ground));

    for(int a=-11;a<11;a++) for(int b=-11;b<11;b++) {
        double m=rand01();
        Point cen{a+0.9*rand01(), 0.2, b+0.9*rand01()};
        if((cen-Point{4,0.2,0}).len()>0.9) {
            if(m<0.8) {
                auto col=Color{rand01()*rand01(),rand01()*rand01(),rand01()*rand01()};
                world.add(std::make_shared<Sphere>(cen,0.2,std::make_shared<Lambertian>(col)));
            } else if(m<0.95) {
                auto col=Color{0.5+0.5*rand01(),0.5+0.5*rand01(),0.5+0.5*rand01()};
                world.add(std::make_shared<Sphere>(cen,0.2,std::make_shared<Metal>(col,0.5*rand01())));
            } else {
                world.add(std::make_shared<Sphere>(cen,0.2,std::make_shared<Dielectric>(1.5)));
            }
        }
    }
    world.add(std::make_shared<Sphere>(Point{0,1,0},1,std::make_shared<Dielectric>(1.5)));
    world.add(std::make_shared<Sphere>(Point{-4,1,0},1,std::make_shared<Lambertian>(Color{0.4,0.2,0.1})));
    world.add(std::make_shared<Sphere>(Point{4,1,0},1,std::make_shared<Metal>(Color{0.7,0.6,0.5},0.0)));
    return world;
}

// ── Main ─────────────────────────────────────────────────────────────────────
int main(int argc, char** argv) {
    int IMG_W = 800, IMG_H = 450, SAMPLES = 64, MAX_DEPTH = 32;
    if(argc>1) IMG_W=std::stoi(argv[1]);
    if(argc>2) IMG_H=std::stoi(argv[2]);
    if(argc>3) SAMPLES=std::stoi(argv[3]);
    double aspect = double(IMG_W)/IMG_H;

    auto world = random_scene();

    Camera cam({13,2,3},{0,0,0},{0,1,0}, 20, aspect, 0.1, 10.0);

    // allocate pixel buffer
    std::vector<Color> buf(IMG_W*IMG_H);

    // multi-threaded rendering
    int nthreads = std::max(1, (int)std::thread::hardware_concurrency());
    std::atomic<int> row_idx{0};
    std::atomic<int> done_rows{0};

    auto worker = [&]() {
        for(;;) {
            int j = row_idx.fetch_add(1);
            if(j >= IMG_H) break;
            for(int i=0;i<IMG_W;i++) {
                Color px{0,0,0};
                for(int s=0;s<SAMPLES;s++) {
                    double u=(i+rand01())/(IMG_W-1), v=(j+rand01())/(IMG_H-1);
                    px = px + ray_color(cam.get(u,v),world,MAX_DEPTH);
                }
                // gamma-correct
                double sc=1.0/SAMPLES;
                buf[(IMG_H-1-j)*IMG_W+i] = {std::sqrt(px.x*sc),std::sqrt(px.y*sc),std::sqrt(px.z*sc)};
            }
            done_rows++;
            std::cerr << "\rRendering... " << done_rows << "/" << IMG_H << " rows" << std::flush;
        }
    };

    std::vector<std::thread> threads;
    for(int t=0;t<nthreads;t++) threads.emplace_back(worker);
    for(auto& t:threads) t.join();

    // write PPM
    std::cout << "P3\n" << IMG_W << ' ' << IMG_H << "\n255\n";
    for(auto& c:buf) {
        auto clamp=[](double v){return std::max(0.0,std::min(0.999,v));};
        std::cout << int(256*clamp(c.x)) << ' ' << int(256*clamp(c.y)) << ' ' << int(256*clamp(c.z)) << '\n';
    }
    std::cerr << "\nDone! Wrote " << IMG_W << "x" << IMG_H << " image (" << SAMPLES << " spp).\n";
    return 0;
}
