// sphere_integral_mask.cxx
// #include <ROOT/Math/IntegratorMultiDim.h>
// #include <ROOT/Math/Functor.h>
#define _USE_MATH_DEFINES

#include <cmath>
#include <iostream>

using namespace std;
using namespace ROOT;
using namespace RooFit;
using namespace RooStats;


double f_xyz(double vrel, double v0, double vesc, const double* v) {
    double normalization = 1.0 / (v0*v0*v0 * std::sqrt(M_PI)* std::sqrt(M_PI)* std::sqrt(M_PI));
    double f = normalization* std::exp(-((v[0]+vrel)*((v[0]+vrel)) + v[1]*v[1]+ v[2]*v[2])/v0/v0);
    return f;
}

struct Masked {
    // Define the region of integration
    double vrel,vm,vesc, v0;
    double operator()(const double* v) const {
        double vx_gal = v[0]+vrel, vy_gal = v[1], vz_gal = v[2];
        if ((vx_gal*vx_gal + vy_gal*vy_gal + vz_gal*vz_gal <= vesc*vesc)
        & (v[0]*v[0]+v[1]*v[1]+v[2]*v[2] >= vm*vm)) return f_xyz(vrel,v0,vesc,v);

        // if ((v[0]*v[0]+v[1]*v[1]+v[2]*v[2] < vm*vm)) return f_xyz(vrel,v0,vesc,v);

        return 0.0;
    }
};

double gdist(double vrel, double vm, double v0, double vesc) {
    Masked m{vrel,vm,vesc,v0};

    ROOT::Math::Functor f([&](const double* u){ return m(u)/std::sqrt(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]); }, 3);
    ROOT::Math::IntegratorMultiDim ig(ROOT::Math::IntegrationMultiDim::kVEGAS); // MC
    ig.SetFunction(f);
    ig.SetRelTolerance(1e-6);

    double vl[3] = {-1000.0, -1000.0, -1000.0};
    double vu[3] = {1000.0, 1000.0, 1000.0};
    double val = ig.Integral(vl, vu);
    std::cout << "g Integral (masked) = " << val << std::endl;
    return val;
}

double hdist(double vrel, double vm, double v0, double vesc) {
    Masked m{vrel,vm,vesc,v0};

    ROOT::Math::Functor f([&](const double* u){ return m(u)*std::sqrt(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]); }, 3);
    ROOT::Math::IntegratorMultiDim ig(ROOT::Math::IntegrationMultiDim::kVEGAS); // MC
    ig.SetFunction(f);
    ig.SetRelTolerance(1e-6);

    double vl[3] = {-1000.0, -1000.0, -1000.0};
    double vu[3] = {1000.0, 1000.0, 1000.0};
    double val = ig.Integral(vl, vu);
    std::cout << "h Integral (masked) = " << val << std::endl;
    return val;
}

double calculate_vrel(double* vs, double* vE, double v0) {
    std::vector<double> vhalo = {0.0, v0, 0.0};  // Halo velocity (0, 238, 0)

    double vx = vs[0] + vE[0] + vhalo[0];
    double vy = vs[1] + vE[1] + vhalo[1];
    double vz = vs[2] + vE[2] + vhalo[2];
    return std::sqrt(vx * vx + vy * vy + vz * vz);
}

void veldists() {
    double vs[3] = {11.1, 12.2, 7.3};
    double omega = 0.0172;
    double delta_t = 1.0; // days from March 22, (2018)
    double vE[3] = {29.8 * (0.9441 * std::cos(omega * delta_t) - 0.0504 * std::sin(omega * delta_t)),
                29.8 * (0.1088 * std::cos(omega * delta_t) + 0.4946 * std::sin(omega * delta_t)),
                29.8 * (0.0042 * std::cos(omega * delta_t) - 0.8677 * std::sin(omega * delta_t))};
    double v0 = 238.0;
    const double vrel= calculate_vrel(vs, vE, v0), vm=100, vesc=544.0;
    Masked m{vrel,vm,vesc,v0};

    ROOT::Math::Functor f([&](const double* u){ return m(u); }, 3);
    ROOT::Math::IntegratorMultiDim ig(ROOT::Math::IntegrationMultiDim::kVEGAS); // MC
    ig.SetFunction(f);
    ig.SetRelTolerance(1e-6);

    double vl[3] = {-1000.0, -1000.0, -1000.0};
    double vu[3] = {1000.0, 1000.0, 1000.0};
    double val = ig.Integral(vl, vu);

    std::cout << "vm = " << vm << "km/s" << std::endl;
    std::cout << "vrel = " << vrel << "km/s" << std::endl;
    std::cout << "f Integral (masked) = " << val << std::endl;

    double g = gdist(vrel,vm,v0,vesc);
    double h = hdist(vrel,vm,v0,vesc);

}
