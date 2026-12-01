// Tests of topology.hgrid section 7 (BladeGen port, not in ENIGMAgrid 0864a8a): the blade stations inside the passage.
//   - A cambered lens in closed form (y = c(x) +- t(x), c = 0.2 x (1 - x), t = 0.1 x (1 - x), chord 1, pitch 0.8; the
//     suction side y = c + t faces +y): the indices and counts (i_le = upstream_nodes, i_te = i_station = i_le +
//     blade_nodes - 1, ni = the sum of the three counts); both stations at their m' on both walls; the wall targets
//     of math.spacing's vinokur_exact_cells from x_F to x_K; the station nodes on the closed-form sides (two distinct
//     nodes); the transition cells w_F and w_K wide in m' (their own knobs, not the wall cells); the periodic lines
//     through the stations' mid-thickness points with slopes tan(inlet_angle) and tan(outlet_angle), every node on
//     them, their cells next to the transitions m' steps w_F and w_K; every column at one m'; the jmax periodic nodes jmin's moved by one pitch, bit for bit;
//     the segments, the transition cells outside them, the two patches; every cell positive.
//   - Another outlet angle moves only the downstream nodes, along theta only (their m' within 1e-15 relative).
//   - Without first_station: the grid of sections 1 to 6 (the same as before, the enigma.hgrid and
//     enigma.hgrid_station tests keep their numbers).
//   - Every refusal of section 7, each naming its cause.
// Rejected wrong implementations (seeded in docs/turbolenza/hgrid_inside_mutations.log): the transition width
// replaced by the wall's cell, the periodic line through the suction node instead of the mid-thickness point, the
// cell along the line not divided by cos(angle), the last station one node off, the law's end cells swapped.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "check.hpp"
#include "enigma/geometry/bladegen.hpp"
#include "enigma/math/spacing.hpp"
#include "enigma/topology/hgrid.hpp"

using namespace enigma::topology;
namespace geo = enigma::geometry;
namespace m = enigma::math;
using m::Vec2;

namespace {

constexpr double kPi = 3.14159265358979323846;

template <class F>
bool throws_invalid(F f, const char* part) {
    try {
        f();
    } catch (const std::invalid_argument& e) {
        const std::string what = e.what();
        if (what.find("hgrid:") == std::string::npos || what.find(part) == std::string::npos) {
            std::printf("  message: %s\n", e.what());
            return false;
        }
        return true;
    } catch (const std::exception& e) {
        std::printf("  other exception: %s\n", e.what());
        return false;
    }
    std::printf("  no exception (expected one naming \"%s\")\n", part);
    return false;
}

double camber(double x) { return 0.2 * x * (1.0 - x); }
double thick(double x) { return 0.1 * x * (1.0 - x); }

// The lens, n points per side, cosine-clustered in x.
geo::PlaneSection lens(int n, double p) {
    geo::PlaneSection s;
    for (int k = 0; k < n; ++k) {
        const double x = k == n - 1 ? 1.0 : 0.5 * (1.0 - std::cos(kPi * k / (n - 1)));
        s.suction_side.push_back(Vec2{x, camber(x) + thick(x)});
        s.pressure_side.push_back(Vec2{x, camber(x) - thick(x)});
    }
    s.suction_piece.assign(s.suction_side.size(), geo::Piece::SuctionBody);
    s.pressure_piece.assign(s.pressure_side.size(), geo::Piece::PressureBody);
    s.leading_edge = s.suction_side.front();
    s.trailing_edge = s.suction_side.back();
    s.pressure_side.front() = s.leading_edge;
    s.pressure_side.back() = s.trailing_edge;
    s.periodic_shift = Vec2{0.0, p};
    return s;
}

HGridOptions options() {
    HGridOptions o;
    o.upstream_nodes = 11;
    o.blade_nodes = 41;
    o.downstream_nodes = 13;
    o.across_nodes = 9;
    o.first_station = 0.05;
    o.first_cell = 0.005;
    o.station = 0.95;
    o.station_cell = 0.004;
    o.first_transition = 0.012;
    o.last_transition = 0.01;
    o.inlet_angle = 0.6;
    o.outlet_angle = -0.25;
    return o;
}

}  // namespace

int main() {
    const double pitch = 0.8;
    const geo::PlaneSection s = lens(401, pitch);
    const HGridOptions o = options();
    const double xf = *o.first_station, xk = *o.station, sf = o.first_cell, sk = o.station_cell;  // chord 1
    const double wf = o.first_transition, wk = o.last_transition;
    const HGrid h = build_hgrid(s, o);
    const auto& b = h.grid.block(0);
    const int ni = b.ni(), nj = b.nj(), J = nj - 1;
    auto x = [&](int i, int j) { return b.at(i, j, 0)[0]; };
    auto y = [&](int i, int j) { return b.at(i, j, 0)[1]; };

    // the indices and counts
    CHECK(h.i_le == o.upstream_nodes);
    CHECK(h.i_te == h.i_le + o.blade_nodes - 1);
    CHECK(h.i_station == h.i_te);
    CHECK(ni == o.upstream_nodes + o.blade_nodes + o.downstream_nodes);
    CHECK(nj == o.across_nodes);
    CHECK(h.report.nonpositive_cells == 0);
    CHECK(h.report.orientation == 1);
    std::printf("  lens: %d x %d, least scaled Jacobian %.4f\n", ni, nj, h.report.scaled_jacobian.summary.min);

    // both stations at their m' on both walls (the root solve's tolerance), the targets of one law between them
    for (int j : {0, J}) {
        CHECK_NEAR(x(h.i_le, j), xf, 1e-14);
        CHECK_NEAR(x(h.i_te, j), xk, 1e-14);
    }
    const std::vector<double> u = m::vinokur_exact_cells(o.blade_nodes, xk - xf, sf, sk);
    double worst = 0.0;
    for (int k = 0; k < o.blade_nodes; ++k)
        for (int j : {0, J})
            worst = std::max(worst, std::abs(x(h.i_le + k, j) - (xf + u[static_cast<std::size_t>(k)] * (xk - xf))));
    CHECK(worst <= 1e-14);
    CHECK_NEAR(x(h.i_le + 1, 0) - x(h.i_le, 0), sf, 1e-13);
    CHECK_NEAR(x(h.i_te, 0) - x(h.i_te - 1, 0), sk, 1e-13);

    // the station nodes on the sides: suction on jmin, pressure one pitch up on jmax (the cubic interpolant of 401
    // points: within 1e-7), two distinct nodes
    for (const double xs : {xf, xk}) {
        const int i = xs == xf ? h.i_le : h.i_te;
        CHECK_NEAR(y(i, 0), camber(xs) + thick(xs), 1e-7);
        CHECK_NEAR(y(i, J) - pitch, camber(xs) - thick(xs), 1e-7);
        CHECK(y(i, 0) - (y(i, J) - pitch) > 0.0);
    }

    // the transition cells: w_F and w_K wide in m'; the periodic lines through the mid-thickness points
    const double mf = 0.5 * (y(h.i_le, 0) + y(h.i_le, J) - pitch), mk = 0.5 * (y(h.i_te, 0) + y(h.i_te, J) - pitch);
    CHECK_NEAR(x(h.i_le, 0) - x(h.i_le - 1, 0), wf, 1e-15);
    CHECK_NEAR(x(h.i_te + 1, 0) - x(h.i_te, 0), wk, 1e-15);
    CHECK_NEAR(y(h.i_le - 1, 0), mf - wf * std::tan(o.inlet_angle), 1e-15);
    CHECK_NEAR(y(h.i_te + 1, 0), mk + wk * std::tan(o.outlet_angle), 1e-15);
    for (int j : {0, J}) {
        const double up = (y(h.i_le - 1, j) - y(0, j)) / (x(h.i_le - 1, j) - x(0, j));
        const double down = (y(ni - 1, j) - y(h.i_te + 1, j)) / (x(ni - 1, j) - x(h.i_te + 1, j));
        CHECK_NEAR(up, std::tan(o.inlet_angle), 1e-12);
        CHECK_NEAR(down, std::tan(o.outlet_angle), 1e-12);
        double off = 0.0;
        for (int i = 0; i < h.i_le; ++i)
            off = std::max(off, std::abs(y(i, j) - y(0, j) - (x(i, j) - x(0, j)) * std::tan(o.inlet_angle)));
        for (int i = h.i_te + 1; i < ni; ++i)
            off = std::max(off, std::abs(y(i, j) - y(ni - 1, j) - (x(i, j) - x(ni - 1, j)) * std::tan(o.outlet_angle)));
        CHECK(off <= 1e-14);
    }
    // the cells next to the transitions along the periodic lines: m' steps w_F and w_K (geometric progression, cell
    // along the line w / cos(angle))
    CHECK_NEAR(x(h.i_le - 1, 0) - x(h.i_le - 2, 0), wf, 1e-12);
    CHECK_NEAR(x(h.i_te + 2, 0) - x(h.i_te + 1, 0), wk, 1e-12);
    CHECK_NEAR(x(0, 0), s.leading_edge[0] - 1.0, 1e-15);  // the default inlet: one chord upstream of the LE point
    CHECK_NEAR(x(ni - 1, 0), s.trailing_edge[0] + 1.0, 1e-15);

    // every column at one m' (the loft of columns along theta), the m' strictly increasing along i
    double lean = 0.0;
    bool increasing = true;
    for (int i = 0; i < ni; ++i) {
        for (int j = 0; j < nj; ++j) lean = std::max(lean, std::abs(x(i, j) - x(i, 0)));
        if (i > 0) increasing = increasing && x(i, 0) > x(i - 1, 0);
    }
    CHECK(lean <= 1e-15);
    CHECK(increasing);
    // jmax: the periodic nodes are jmin's moved by one pitch, bit for bit
    bool moved = true;
    for (int i = 0; i < ni; ++i)
        if (i < h.i_le || i > h.i_te) moved = moved && x(i, J) == x(i, 0) && y(i, J) == y(i, 0) + pitch;
    CHECK(moved);

    // segments (the transition cells outside them) and patches
    int periodic = 0, wall = 0;
    for (const auto& seg : b.boundaries()) {
        if (seg.face != enigma::core::Face::JMin && seg.face != enigma::core::Face::JMax) continue;
        const int a = seg.range.begin[0], e = seg.range.end[0];
        if (seg.kind == enigma::core::BoundaryKind::Wall) {
            ++wall;
            CHECK(a == h.i_le);
            CHECK(e == h.i_te);
        } else {
            ++periodic;
            CHECK((a == 0 && e == h.i_le - 1) || (a == h.i_te + 1 && e == ni - 1));
        }
    }
    CHECK(wall == 2);
    CHECK(periodic == 4);
    CHECK(h.grid.patches().size() == 2);
    for (std::size_t k = 0; k < h.grid.patches().size(); ++k) {
        const auto& pt = h.grid.patches()[k];
        CHECK(pt.receiver.range.begin[0] == (k == 0 ? 0 : h.i_te + 1));
        CHECK(pt.receiver.range.end[0] == (k == 0 ? h.i_le - 1 : ni - 1));
        CHECK(h.grid.check_coincidence(k).max_distance == 0.0);
    }

    // another outlet angle: only the downstream nodes move, along theta only
    {
        HGridOptions o2 = o;
        o2.outlet_angle = 0.3;
        const HGrid h2 = build_hgrid(s, o2);
        const auto& b2 = h2.grid.block(0);
        bool same = true, theta_only = true;
        for (int j = 0; j < nj; ++j)
            for (int i = 0; i < ni; ++i) {
                const auto& p = b.at(i, j, 0);
                const auto& q = b2.at(i, j, 0);
                if (i <= h.i_te) same = same && p[0] == q[0] && p[1] == q[1];
                else theta_only = theta_only && std::abs(p[0] - q[0]) <= 1e-15 * std::abs(p[0]) && p[1] != q[1];
            }
        CHECK(same);
        CHECK(theta_only);
    }

    // without first_station: sections 1 to 6 (here section 6 with the same station)
    {
        HGridOptions o6 = o;
        o6.first_station.reset();
        o6.station_nodes = 7;
        const HGrid h6 = build_hgrid(s, o6);
        CHECK(h6.i_le == o.upstream_nodes - 1);
        CHECK(h6.i_station == h6.i_te - 6);
        CHECK(h6.grid.block(0).ni() == o.upstream_nodes + o.blade_nodes + o.downstream_nodes - 2);
    }

    // refusals
    auto refused = [&](auto edit, const char* part) {
        HGridOptions q = o;
        edit(q);
        return throws_invalid([&] { (void)build_hgrid(s, q); }, part);
    };
    CHECK(refused([](HGridOptions& q) { q.station.reset(); }, "needs the last one"));
    CHECK(refused([](HGridOptions& q) { q.first_station = std::nan(""); }, "first station must be finite"));
    CHECK(refused([](HGridOptions& q) { q.first_station = 0.95; }, "upstream of the last one"));
    CHECK(refused([](HGridOptions& q) { q.first_cell = 0.0; }, "first_cell must be finite"));
    CHECK(refused([](HGridOptions& q) { q.station_cell = -1.0; }, "station_cell must be finite"));
    CHECK(refused([](HGridOptions& q) { q.first_transition = 0.0; }, "first_transition must be finite"));
    CHECK(refused([](HGridOptions& q) { q.last_transition = std::nan(""); }, "last_transition must be finite"));
    CHECK(refused([](HGridOptions& q) { q.wall_law = WallLaw::ArcLength; }, "meridional wall law"));
    CHECK(refused([](HGridOptions& q) { q.first_station = -0.01; }, "cuts the suction side's points 0 times"));
    CHECK(refused([](HGridOptions& q) { q.station = 1.01; }, "cuts the suction side's points 0 times"));
    CHECK(refused([](HGridOptions& q) { q.station = 1.0; }, "not strictly between the splits"));  // the TE point
    CHECK(refused([](HGridOptions& q) { q.first_cell = 0.9; }, "is not below the m' length"));
    CHECK(refused([](HGridOptions& q) { q.inlet = 0.039; }, "upstream of the last upstream periodic node"));
    CHECK(refused([](HGridOptions& q) { q.outlet = 0.959; }, "downstream of the first downstream periodic node"));
    CHECK(refused([](HGridOptions& q) { q.first_transition = 0.2; }, "uniform cell"));
    // a closed passage (pitch 0.03 below the lens's thickness 0.05 along theta): the blade columns' heights are
    // negative, the fold check refuses
    {
        const geo::PlaneSection closed = lens(401, 0.03);
        CHECK(throws_invalid([&] { (void)build_hgrid(closed, o); }, "cells with a scaled Jacobian <= 0"));
    }
    // a station beyond the TE side's extreme: a hooked tail whose suction side turns back past the TE point
    {
        geo::PlaneSection t = s;
        // the pressure side's last but one point pushed downstream of the TE point: its points cross x = 1.001 twice
        const std::size_t n = t.pressure_side.size();
        t.pressure_side[n - 2] = Vec2{1.002, t.pressure_side[n - 2][1]};
        HGridOptions q = o;
        q.station = 1.001;
        q.station_cell = 1e-4;
        CHECK(throws_invalid([&] { (void)build_hgrid(t, q); }, "pressure side's 2 times"));
    }
    if (enigma::test::failures() == 0) std::printf("test_hgrid_inside: all checks passed\n");
    return enigma::test::failures() == 0 ? 0 : 1;
}
