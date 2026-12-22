
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

#include "PROPOSAL/Constants.h"
#include "PROPOSAL/math/MathMethods.h"
#include "PROPOSAL/medium/Medium.h"
#include "PROPOSAL/particle/ParticleDef.h"
#include "PROPOSAL/scattering/multiple_scattering/Coefficients.h"
#include "PROPOSAL/scattering/multiple_scattering/Moliere.h"
#include <CubicInterpolation/Axis.h>
#include "PROPOSAL/Logging.h"

using namespace PROPOSAL::multiple_scattering;

double Moliere::GetPrefactor(double ei, double grammage) {
    double momentum_Sq = (ei - mass) * (ei + mass);
    double beta_Sq = 1. / (1. + mass * mass / momentum_Sq); // beta^2 = (v/c)^2

    // beta^2 p^2 with beta^2 = (v/c)^2 = 1/(1+m^2/p^2)
    double beta_p_Sq = momentum_Sq / ei;
    beta_p_Sq *= beta_p_Sq;

    double chi_0 = 0.;

    std::vector<double> chi_A_Sq; // screening angle^2 in rad^2
    chi_A_Sq.resize(numComp_);

    for (int i = 0; i < numComp_; i++) {
        // Calculate Chi_0 * p
        chi_0 = ME * ALPHA * std::pow(Zi_[i] * 128. / (9. * PI * PI), 1. / 3.);
        // Calculate Chi_a^2
        chi_A_Sq[i] = chi_0 * chi_0 / momentum_Sq
                      * (1.13 + 3.76 * ALPHA * ALPHA * Zi_[i] * Zi_[i] / beta_Sq);
    }

    // Calculate Chi_c^2
    chiCSq_ = ((4. * PI * NA * ALPHA * ALPHA * HBAR * HBAR * SPEED * SPEED)
               * (grammage) / beta_p_Sq)
              * ZSq_A_average_;

    // Calculate B

    for (int i = 0; i < numComp_; i++) {
        // calculate B-ln(B) = ln(chi_c^2/chi_a^2)+1-2*EULER_MASCHERONI via
        // Newton-Raphson method
        double xn = 15.;

        for (int n = 0; n < 6; n++) {
            if (xn < 0)
                return 0; // xn would become nan for further iterations
            xn = xn
                 * ((1. - std::log(xn) - std::log(chiCSq_ / chi_A_Sq[i]) - 1.
                     + 2. * EULER_MASCHERONI)
                    / (1. - xn));
        }

        //  Check for inappropriate values of B. If B < 4.5 it is practical to
        //  assume no deviation.
        if ((xn < 4.5) || xn != xn) {
            return 0;
        }

        B_[i] = xn;
    }

    double pre_factor = std::sqrt(chiCSq_ * B_[max_weight_index_]);
    return pre_factor;
}

ScatteringOffset Moliere::CalculateRandomAngle(
    double grammage, double ei, double ef, const std::array<double, 4>& rnd)
{
    (void)ef;
    ScatteringOffset offsets;

    auto pre_factor = GetPrefactor(ei, grammage);

    if (pre_factor == 0)
        return offsets;

    auto rnd1 = GetRandom(pre_factor, rnd[0]);
    auto rnd2 = GetRandom(pre_factor, rnd[1]);

    offsets.sx = 0.5 * (rnd1 / SQRT3 + rnd2);
    offsets.tx = rnd2;

    rnd1 = GetRandom(pre_factor, rnd[2]);
    rnd2 = GetRandom(pre_factor, rnd[3]);

    offsets.sy = 0.5 * (rnd1 / SQRT3 + rnd2);
    offsets.ty = rnd2;

    return offsets;
}

double Moliere::CalculateScatteringAngle(double grammage, double ei, double ef, double rnd) {
    (void)ef;

    auto pre_factor = GetPrefactor(ei, grammage);

    if (pre_factor == 0)
        return 0;

    return GetRandom(pre_factor, rnd);
};

double Moliere::CalculateScatteringAngle2D(double grammage, double ei, double ef, double rnd1, double rnd2) {
    (void)ef;

    auto pre_factor = GetPrefactor(ei, grammage);

    if (pre_factor == 0)
        return 0;

    auto angle1 = GetRandom(pre_factor, rnd1);
    auto angle2 = GetRandom(pre_factor, rnd2);

    return std::sqrt(angle1 * angle1 + angle2 * angle2);
};

//----------------------------------------------------------------------------//
//----------------------------------------------------------------------------//
//--------------------------------constructors--------------------------------//
//----------------------------------------------------------------------------//
//----------------------------------------------------------------------------//

Moliere::Moliere(const ParticleDef& particle_def, Medium const& medium)
    : Parametrization(particle_def.mass)
    , numComp_(medium.GetNumComponents())
    , ZSq_A_average_(0.0)
    , Zi_(numComp_)
    , weight_ZZ_(numComp_)
    , weight_ZZ_sum_(0.)
    , max_weight_index_(0)
    , chiCSq_(0.0)
    , B_(numComp_)
{
    std::vector<double> Ai(numComp_,
        0); // atomic number of different components
    std::vector<double> ki(
        numComp_, 0); // number of atoms in molecule of different components
    std::vector<double> weight(
        numComp_, 0); // number of atoms in molecule of different components
    double A_sum = 0.;

    for (int i = 0; i < numComp_; i++) {
        Component component = medium.GetComponents().at(i);
        Zi_[i] = component.GetNucCharge();
        ki[i] = component.GetAtomInMolecule();
        Ai[i] = component.GetAtomicNum();

        A_sum += ki[i] * Ai[i];
    }

    double A_average = 0.;
    double ZSq_average = 0.;

    for (int i = 0; i < numComp_; i++) {
        weight[i] = ki[i] * Ai[i] / A_sum;
        A_average += weight[i] * Ai[i];
        weight_ZZ_[i] = weight[i] * Zi_[i] * Zi_[i];
        weight_ZZ_sum_ += weight_ZZ_[i];

        // Calculate Z^2_average for Chi_c^2
        // in case of an electron, replace Z^2 by Z(Z+1) to take into account
        // scatterings on atomic electrons in the medium
        if (mass == ME)
            ZSq_average += weight[i] * Zi_[i] * (Zi_[i] + 1.);
        else
            ZSq_average += weight_ZZ_[i];
    }
    weight_ZZ_sum_ = 1. / weight_ZZ_sum_;
    ZSq_A_average_ = ZSq_average / A_average;

    // guessing an initial value by assuming a gaussian distribution
    // only regarding the component with maximum weight
    // needed in the method GetRandom()
    for (int i = 0; i + 1 < numComp_; i++) {
        if (weight[i + 1] > weight[i])
            max_weight_index_ = i + 1;
    }
}

//----------------------------------------------------------------------------//
//----------------------------------------------------------------------------//

bool Moliere::compare(const Parametrization& scattering) const
{
    auto sc = dynamic_cast<const Moliere*>(&scattering);

    if (!sc)
        return false;
    else if (numComp_ != sc->numComp_)
        return false;
    else if (ZSq_A_average_ != sc->ZSq_A_average_)
        return false;
    else if (Zi_ != sc->Zi_)
        return false;
    else if (weight_ZZ_ != sc->weight_ZZ_)
        return false;
    else if (weight_ZZ_sum_ != sc->weight_ZZ_sum_)
        return false;
    else if (max_weight_index_ != sc->max_weight_index_)
        return false;
    else if (chiCSq_ != sc->chiCSq_)
        return false;
    else if (B_ != sc->B_)
        return false;
    else
        return true;
}

void Moliere::print(std::ostream& os) const { os << "work in progress\n"; }

//----------------------------------------------------------------------------//
//----------------------------------------------------------------------------//
//-------------------------private member functions---------------------------//
//----------------------------------------------------------------------------//
//----------------------------------------------------------------------------//

//----------------------------------------------------------------------------//
//--------------------------calculate distribution----------------------------//
//----------------------------------------------------------------------------//

double Moliere::f1M(double x)
{
    // approximation for large numbers to avoid numerical errors
    if (x > 12.)
        return 0.5 * std::sqrt(PI)
            / (std::pow(x, 1.5) * std::pow(1. - 4.5 / x, 2. / 3.));

    double sum = c1[69];

    // Horner's method
    for (int p = 68; p >= 0; p--)
        sum = sum * x + c1[p];

    return sum;
}

//----------------------------------------------------------------------------//

double f2Mlarge(double x)
{
    double a = 0.00013567765224589459194769192063035;
    double b = -0.0022635502525409950842771866774683;
    double c = 0.0098037758070269476889935233998585;

    // the junction of both parametrizations is smoothed by an interpolation
    // parabola
    if ((x >= 4.25 * 4.25) && (x <= 6.5 * 6.5))
        return a * x + b * std::sqrt(x) + c;

    double sum = 0;

    for (int p = 2; p < 13; p++) {
        sum += PROPOSAL::c2large[p] * (0.5 * std::log(x) + PROPOSAL::s2large[p])
            * std::pow(x, -(p + 0.5));
    }

    return sum;
}

double Moliere::f2M(double x)
{
    // approximation for larger x to avoid numerical errors
    if (x > 4.25 * 4.25)
        return f2Mlarge(x);

    double sum = c2[69];

    for (int p = 68; p >= 0; p--)
        sum = sum * x + c2[p];

    return sum;
}

//----------------------------------------------------------------------------//

double Moliere::f(double theta)
{
    double y1 = 0;

    for (int i = 0; i < numComp_; i++) {
        double x = theta * theta / (chiCSq_ * B_[i]);

        y1 += weight_ZZ_[i] / std::sqrt(chiCSq_ * B_[i] * PI)
            * (std::exp(-x) + f1M(x) / B_[i] + f2M(x) / (B_[i] * B_[i]));
    }

    return y1 * weight_ZZ_sum_;
}

//----------------------------------------------------------------------------//
//----------------------calculate indefinite integral-------------------------//
//----------------------------------------------------------------------------//

double F1Mlarge(double x)
{
    double sum = PROPOSAL::C1large[14];

    // Horner's method
    for (int p = 13; p >= 0; p--)
        sum = PROPOSAL::C1large[p] + sum / x;

    return sum;
}

double Moliere::F1M(double x)
{
    if (x > 12.)
        return F1Mlarge(x);

    double sum = c1[69] / (2. * 69 + 1.);

    // Horner's method
    for (int p = 68; p >= 0; p--)
        sum = sum * x + c1[p] / (2. * p + 1.);

    return sum * std::sqrt(std::max(x, 0.));
}

//----------------------------------------------------------------------------//

double F2Mlarge(double x)
{
    double a = -0.00026360133958801203364619158975302;
    double b = 0.0039965027465457608410459577896745;
    double c = -0.016305842044996649714549974419242;

    // the junction of both parametrizations is smoothed by an interpolation
    // parabola
    if ((x >= 4.25 * 4.25) && (x <= 6.5 * 6.5))
        return a * x + b * std::sqrt(x) + c;

    double sum = 0;

    for (int p = 2; p < 13; p++) {
        sum += -0.5 * PROPOSAL::c2large[p] / p
            * (0.5 / p + 0.5 * std::log(x) + PROPOSAL::s2large[p])
            * std::pow(x, -p);
    }

    return sum;
}

double Moliere::F2M(double x)
{
    if (x > 4.25 * 4.25)
        return F2Mlarge(x);

    double sum = c2[69] / (2. * 69 + 1.);

    for (int p = 68; p >= 0; p--)
        sum = sum * x + c2[p] / (2. * p + 1.);

    return sum * std::sqrt(std::max(x, 0.));
}

//----------------------------------------------------------------------------//

double Moliere::F(double theta)
{
    double y1 = 0;

    for (int i = 0; i < numComp_; i++) {
        double x = theta * theta / (chiCSq_ * B_[i]);

        y1 += weight_ZZ_[i]
            * (0.5 * std::erf(std::sqrt(std::max(x, 0.)))
                + std::sqrt(1. / PI)
                    * (F1M(x) / B_[i] + F2M(x) / (B_[i] * B_[i])));
    }

    return (theta < 0.) ? (-1.) * y1 * weight_ZZ_sum_ : y1 * weight_ZZ_sum_;
}

//----------------------------------------------------------------------------//

void Moliere::fFM(double x, double& f1, double& f2, double& F1, double& F2)
{
    f1 = f1M(x);
    f2 = f2M(x);
    F1 = F1M(x);
    F2 = F2M(x);
}

// Same arithmetic as f(theta) and F(theta), but the four tables are evaluated
// together for each component.
void Moliere::fF(double theta, double& f_val, double& F_val)
{
    double y1_f = 0;
    double y1_F = 0;

    for (int i = 0; i < numComp_; i++) {
        double x = theta * theta / (chiCSq_ * B_[i]);

        double f1, f2, F1, F2;
        fFM(x, f1, f2, F1, F2);

        y1_f += weight_ZZ_[i] / std::sqrt(chiCSq_ * B_[i] * PI)
            * (std::exp(-x) + f1 / B_[i] + f2 / (B_[i] * B_[i]));

        y1_F += weight_ZZ_[i]
            * (0.5 * std::erf(std::sqrt(std::max(x, 0.)))
                + std::sqrt(1. / PI)
                    * (F1 / B_[i] + F2 / (B_[i] * B_[i])));
    }

    f_val = y1_f * weight_ZZ_sum_;
    F_val = (theta < 0.) ? (-1.) * y1_F * weight_ZZ_sum_ : y1_F * weight_ZZ_sum_;
}

//----------------------------------------------------------------------------//
//-------------------------generate random angle------------------------------//
//----------------------------------------------------------------------------//

double Moliere::GetRandom(double pre_factor, double rnd)
{
    //  Generate random angles following Moliere's distribution by comparing a
    //  uniformly distributed random number with the integral of the
    //  distribution. Therefore, determine the angle where the integral is equal
    //  to the random number.

    // Newton-Raphson method:
    double theta_n;

    // guessing an initial value by assuming a gaussian distribution
    // only regarding the component with maximum weight
    double theta_np1 = pre_factor * normalppf(rnd) / SQRT2;

    // rnd element of ]-0.5,0.5]
    rnd = rnd - 0.5;

    // iterating until the number of correct digits is greater than 4
    unsigned int i = 0;
    do {
        i++;
        theta_n = theta_np1;
        double f_n, F_n;
        fF(theta_n, f_n, F_n);
        theta_np1 = theta_n - (F_n - rnd) / f_n;
        if (i == 100) {
            Logging::Get("proposal.scattering")->warn(
                    "Iteration in Moliere::GetRandom did not converge after 100 iterations. "
                    "Return current value theta = {} (previous iteration: theta = {}", theta_np1, theta_n);
            return theta_np1;
        }
    } while (std::abs((theta_n - theta_np1) / theta_np1) > 1e-4);

    return theta_np1;
}

// ------------------------------------------------------------------------- //
// Joint evaluation of the four Moliere tables. The tables f1M, f2M, F1M and
// F2M are cubic_splines::CubicSplines on the same LinAxis, i.e. boost
// cardinal_cubic_b_spline objects with the same knots. The spline basis
// weights depend only on x, so they are computed once and applied to the four
// coefficient sets. The coefficients and the evaluation repeat the arithmetic
// of cubic_splines::CubicSplines (CubicInterpolation 0.1.5) and
// boost::math::interpolators::detail::cardinal_cubic_b_spline_imp
// (Boost 1.85) operation by operation, so the results are bit-identical. This
// is verified when the tables are built; on any difference the joint
// evaluation is switched off and the four interpolants are used as before.
// ------------------------------------------------------------------------- //

namespace {
// boost::math::interpolators::detail::b3_spline<double>
inline double b3_spline(double x)
{
    constexpr double sixth = 1.666666666666666666666666666666666666e-01;
    double absx = std::abs(x);
    if (absx < 1) {
        double y = 2 - absx;
        double z = 1 - absx;
        return sixth * (y * y * y - 4 * z * z * z);
    }
    if (absx < 2) {
        double y = 2 - absx;
        return sixth * y * y * y;
    }
    return static_cast<double>(0);
}

// boost::math::differentiation::finite_difference_derivative<F, double, 6>
template <class F> double finite_difference_derivative_6(const F f, double x)
{
    const double eps = (std::numeric_limits<double>::epsilon)();
    double h = std::pow(eps / 168, static_cast<double>(1) / static_cast<double>(7));
    // detail::make_xph_representable
    double temp = x + h;
    h = temp - x;
    if (h == 0)
        h = std::nextafter(x, (std::numeric_limits<double>::max)()) - x;

    double yh = f(x + h);
    double ymh = f(x - h);
    double y1 = yh - ymh;
    double y2 = f(x - 2 * h) - f(x + 2 * h);
    double y3 = f(x + 3 * h) - f(x - 3 * h);
    return (y3 + 9 * y2 + 45 * y1) / (60 * h);
}

// cardinal_cubic_b_spline_imp<double> constructor with left_endpoint = 0 and
// step_size = 1 (as used by cubic_splines::CubicSplines)
void cardinal_cubic_b_spline_coefficients(std::vector<double> const& f,
    double left_endpoint_derivative, double right_endpoint_derivative,
    std::vector<double>& m_beta, double& m_avg)
{
    double const step_size = 1;
    double const m_h_inv = 1 / step_size;
    std::size_t length = f.size();
    double a1 = left_endpoint_derivative;
    double b1 = right_endpoint_derivative;

    m_avg = 0;
    m_beta.resize(length + 2, std::numeric_limits<double>::quiet_NaN());

    double t = 1;
    for (size_t i = 0; i < length; ++i) {
        m_avg += (f[i] - m_avg) / t;
        t += 1;
    }

    std::vector<double> rhs(length + 2, std::numeric_limits<double>::quiet_NaN());
    std::vector<double> super_diagonal(length + 2, std::numeric_limits<double>::quiet_NaN());

    rhs[0] = -2 * step_size * a1;
    rhs[rhs.size() - 1] = -2 * step_size * b1;

    super_diagonal[0] = 0;

    for (size_t i = 1; i < rhs.size() - 1; ++i) {
        rhs[i] = 6 * (f[i - 1] - m_avg);
        super_diagonal[i] = 1;
    }

    super_diagonal[1] = static_cast<double>(0.5);
    rhs[1] = (rhs[1] - rhs[0]) / 4;

    for (size_t i = 2; i < rhs.size() - 1; ++i) {
        double diagonal = 4 - super_diagonal[i - 1];
        rhs[i] = (rhs[i] - rhs[i - 1]) / diagonal;
        super_diagonal[i] /= diagonal;
    }

    double final_subdiag = -super_diagonal[rhs.size() - 3];
    rhs[rhs.size() - 1] = (rhs[rhs.size() - 1] - rhs[rhs.size() - 3]) / final_subdiag;
    double final_diag = -1 / final_subdiag;

    final_diag = final_diag - super_diagonal[rhs.size() - 2];
    rhs[rhs.size() - 1] = rhs[rhs.size() - 1] - rhs[rhs.size() - 2];

    m_beta[rhs.size() - 1] = rhs[rhs.size() - 1] / final_diag;
    for (size_t i = rhs.size() - 2; i > 0; --i) {
        m_beta[i] = rhs[i] - super_diagonal[i] * m_beta[i + 1];
    }
    m_beta[0] = m_beta[2] + rhs[0];
    (void)m_h_inv;
}

bool same_bits(double a, double b)
{
    uint64_t ia, ib;
    std::memcpy(&ia, &a, sizeof(double));
    std::memcpy(&ib, &b, sizeof(double));
    return ia == ib;
}
} // namespace

struct MoliereInterpol::JointSplines {
    static constexpr size_t n_tables = 4;
    cubic_splines::Axis<double> const* axis = nullptr; // shared knots
    std::array<std::vector<double>, n_tables> beta;
    std::array<double, n_tables> avg;
    double m_h_inv = 1;
    double m_a = 0;
    // evaluation data: LinAxis low and stepsize, and the coefficients of the
    // four tables interleaved, coef[4 * k + j] = beta[j][k]
    double axis_low = 0;
    double axis_stepsize = 1;
    long n_beta = 0;
    std::vector<double> coef;

    // definitions of the cubic_splines::CubicSplines tables
    explicit JointSplines(
        std::array<cubic_splines::CubicSplines<double>::Definition const*, n_tables> defs)
    {
        axis = defs[0]->axis.get();
        for (size_t j = 0; j < n_tables; ++j) {
            auto const& def = *defs[j];
            // cubic_splines::CubicSplines<T>::CubicSplines(Definition const&)
            auto func = [&def](double x) {
                auto fx = def.f(x);
                if (def.f_trafo)
                    fx = def.f_trafo->transform(fx);
                return fx;
            };
            auto y = std::vector<double>(def.axis->required_nodes());
            for (size_t n = 0; n < y.size(); ++n)
                y[n] = func(def.axis->back_transform(n));
            auto f_derivate = [func, axis = def.axis.get()](double t) {
                return func(axis->back_transform(t));
            };
            auto diff_low = finite_difference_derivative_6(f_derivate, static_cast<double>(0));
            auto diff_up = finite_difference_derivative_6(f_derivate, static_cast<double>(y.size() - 1));
            cardinal_cubic_b_spline_coefficients(y, diff_low, diff_up, beta[j], avg[j]);
        }
        axis_low = axis->GetLow();
        axis_stepsize = axis->GetStepsize();
        n_beta = static_cast<long>(beta[0].size());
        coef.resize(n_tables * beta[0].size());
        for (size_t k = 0; k < beta[0].size(); ++k)
            for (size_t j = 0; j < n_tables; ++j)
                coef[n_tables * k + j] = beta[j][k];
    }

    // cardinal_cubic_b_spline_imp<double>::operator() for all tables at x,
    // after the transformation of the cubic_splines::LinAxis,
    // LinAxis<double>::transform(x) = (x - low) / stepsize
    void evaluate(double x, double* z) const
    {
        double xt = (x - axis_low) / axis_stepsize;
        double t = m_h_inv * (xt - m_a) + 1;

        size_t k_min = static_cast<size_t>((std::max)(static_cast<long>(0), static_cast<long>(std::ceil(t - 2))));
        size_t k_max = static_cast<size_t>((std::max)((std::min)(n_beta - 1, static_cast<long>(std::floor(t + 2))), 0l));

        double z0 = avg[0];
        double z1 = avg[1];
        double z2 = avg[2];
        double z3 = avg[3];
        double const* c = coef.data() + n_tables * k_min;
        for (size_t k = k_min; k <= k_max; ++k, c += n_tables) {
            double w = b3_spline(t - k);
            z0 += c[0] * w;
            z1 += c[1] * w;
            z2 += c[2] * w;
            z3 += c[3] * w;
        }
        z[0] = z0;
        z[1] = z1;
        z[2] = z2;
        z[3] = z3;
    }
};

MoliereInterpol::MoliereInterpol(const ParticleDef& p_def, const Medium& medium) : Moliere(p_def, medium) {
    // initialize interpolation tables
    Logging::Get("proposal.scattering")->debug("Initialize interpooation tables for MoliereInterpol.");

    auto def_f1M = cubic_splines::CubicSplines<double>::Definition();
    def_f1M.f = [&](double x) {return Moliere::f1M(x);};
    def_f1M.axis = std::make_unique<cubic_splines::LinAxis<double>>(0.f, 20, size_t(100));
    f1M_interpolant_ = std::make_shared<interpolant_t>(std::move(def_f1M));

    auto def_f2M = cubic_splines::CubicSplines<double>::Definition();
    def_f2M.f = [&](double x) {return Moliere::f2M(x);};
    def_f2M.axis = std::make_unique<cubic_splines::LinAxis<double>>(0.f, 20, size_t(100));
    f2M_interpolant_ = std::make_shared<interpolant_t>(std::move(def_f2M));

    auto def_F1M = cubic_splines::CubicSplines<double>::Definition();
    def_F1M.f = [&](double x) {return Moliere::F1M(x);};
    def_F1M.axis = std::make_unique<cubic_splines::LinAxis<double>>(0.f, 20, size_t(100));
    F1M_interpolant_ = std::make_shared<interpolant_t>(std::move(def_F1M));

    auto def_F2M = cubic_splines::CubicSplines<double>::Definition();
    def_F2M.f = [&](double x) {return Moliere::F2M(x);};
    def_F2M.axis = std::make_unique<cubic_splines::LinAxis<double>>(0.f, 20, size_t(100));
    F2M_interpolant_ = std::make_shared<interpolant_t>(std::move(def_F2M));

    auto interpolants = std::array<interpolant_t const*, 4> { f1M_interpolant_.get(),
        f2M_interpolant_.get(), F1M_interpolant_.get(), F2M_interpolant_.get() };
    auto defs = std::array<cubic_splines::CubicSplines<double>::Definition const*, 4> {};
    for (size_t j = 0; j < 4; ++j)
        defs[j] = &interpolants[j]->GetDefinition();
    auto joint = std::make_shared<JointSplines>(defs);

    // check that the joint evaluation reproduces the interpolants bit by bit
    bool identical = true;
    size_t n_check = 4000;
    for (size_t i = 0; i <= n_check && identical; ++i) {
        for (double x : { 20. * i / n_check, 20. * (i + 0.37) / n_check }) {
            if (x > 20.)
                continue;
            double z[4];
            joint->evaluate(x, z);
            for (size_t j = 0; j < 4; ++j)
                identical = identical && same_bits(z[j], interpolants[j]->evaluate(x));
        }
    }
    if (identical)
        joint_ = joint;
    else
        Logging::Get("proposal.scattering")->warn("MoliereInterpol: joint table "
            "evaluation differs from the interpolants, using the interpolants.");
}

void MoliereInterpol::fFM(double x, double& f1, double& f2, double& F1, double& F2)
{
    // same as f1M, f2M, F1M, F2M: tables for 0 <= x <= 20
    if (joint_ && x >= 0. && x <= 20.) {
        double z[4];
        joint_->evaluate(x, z);
        f1 = z[0];
        f2 = z[1];
        F1 = z[2];
        F2 = z[3];
        return;
    }
    Moliere::fFM(x, f1, f2, F1, F2);
}

double MoliereInterpol::f1M(double x)
{
    if (x > 20.)
        return Moliere::f1M(x); // use analytical evaluation outside range of interpolation tables
    return f1M_interpolant_->evaluate(x);
}

double MoliereInterpol::f2M(double x)
{
    if (x > 20)
        return Moliere::f2M(x);  // use analytical evaluation outside range of interpolation tables
    return f2M_interpolant_->evaluate(x);
}

double MoliereInterpol::F1M(double x)
{
    if (x > 20.)
        return Moliere::F1M(x); // use analytical evaluation outside range of interpolation tables
    return F1M_interpolant_->evaluate(x);
}

double MoliereInterpol::F2M(double x)
{
    if (x > 20)
        return Moliere::F2M(x); // use analytical evaluation outside range of interpolation tables
    return F2M_interpolant_->evaluate(x);
}