// Tests of topology.hgrid section 6 (BladeGen port, not in ENIGMAgrid 0864a8a): the fixed column.
//   - The closed form on a straight cascade of flat plates (zero thickness, walls y = x tan g and the same one pitch
//     up): the two laws' targets are math.spacing's vinokur_exact_cells, the column lies at the station on both walls,
//     the cells on both sides of it are s_K, the LE and TE cells s_le and s_te, every column along theta.
//   - The column index: i_station = i_te - station_nodes + 1 (an off-by-one shifts every node of the second law).
//   - Without a station: ENIGMAgrid's single law, and i_station = -1.
//   - Every refusal of section 6, each naming its cause.
// Rejected wrong implementations: the two laws' cells swapped (s_K at the LE end), the second law over the first
// law's length, the station node not shared (counts off by one), i_station off by one, the arc-length law accepted.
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

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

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
    return false;
}

// A flat plate of chord 1 at the angle g from +x, n points per side (identical sides), pitch p.
geo::PlaneSection plate(double g, int n, double p) {
    geo::PlaneSection s;
    for (int k = 0; k < n; ++k) {
        const double t = static_cast<double>(k) / (n - 1);
        s.suction_side.push_back(Vec2{t * std::cos(g), t * std::sin(g)});
    }
    s.suction_side.back() = Vec2{std::cos(g), std::sin(g)};
    s.pressure_side = s.suction_side;
    s.suction_piece.assign(s.suction_side.size(), geo::Piece::SuctionBody);
    s.pressure_piece.assign(s.pressure_side.size(), geo::Piece::PressureBody);
    s.leading_edge = s.suction_side.front();
    s.trailing_edge = s.suction_side.back();
    s.periodic_shift = Vec2{0.0, p};
    return s;
}

HGridOptions options(double station) {
    HGridOptions o;
    o.upstream_nodes = 9;
    o.blade_nodes = 41;
    o.downstream_nodes = 9;
    o.across_nodes = 9;
    o.le_cell = 0.01;
    o.te_cell = 0.005;
    o.station = station;
    o.station_nodes = 7;
    o.station_cell = 0.004;
    return o;
}

}  // namespace

int main() {
    const double g = 0.5, pitch = 0.8;
    const geo::PlaneSection s = plate(g, 21, pitch);
    const double chord = m::norm(s.trailing_edge - s.leading_edge);
    const double x_te = std::cos(g);
    const double station = 0.7 * x_te;
    const HGridOptions o = options(station);
    const HGrid h = build_hgrid(s, o);
    const auto& b = h.grid.block(0);
    const int nj = b.nj();
    auto x = [&](int i, int j) { return b.at(i, j, 0)[0]; };
    auto y = [&](int i, int j) { return b.at(i, j, 0)[1]; };

    // the column index and the counts (the station node shared by both laws)
    CHECK(h.i_le == o.upstream_nodes - 1);
    CHECK(h.i_te == h.i_le + o.blade_nodes - 1);
    CHECK(h.i_station == h.i_te - o.station_nodes + 1);
    CHECK(h.i_station == h.i_le + o.blade_nodes - o.station_nodes);
    CHECK(b.ni() == o.upstream_nodes + o.blade_nodes + o.downstream_nodes - 2);
    CHECK(h.report.nonpositive_cells == 0);
    CHECK(h.report.orientation == 1);

    // the column at the station on both walls (the root solve's tolerance, section 4)
    const int is = h.i_station;
    CHECK_NEAR(x(is, 0), station, 1e-14);
    CHECK_NEAR(x(is, nj - 1), station, 1e-14);

    // the targets of the two laws in closed form (the walls are straight, the LE split is the LE point (0, 0) and the
    // TE split the TE point)
    const int n1 = o.blade_nodes - o.station_nodes + 1, n2 = o.station_nodes;
    const std::vector<double> u1 = m::vinokur_exact_cells(n1, station, o.le_cell * chord, o.station_cell * chord);
    const std::vector<double> u2 =
        m::vinokur_exact_cells(n2, x_te - station, o.station_cell * chord, o.te_cell * chord);
    double worst = 0.0;
    for (int k = 0; k < n1; ++k)
        for (int j : {0, nj - 1})
            worst = std::max(worst, std::abs(x(h.i_le + k, j) - u1[static_cast<std::size_t>(k)] * station));
    for (int k = 0; k < n2; ++k)
        for (int j : {0, nj - 1})
            worst = std::max(worst, std::abs(x(is + k, j) - (station + u2[static_cast<std::size_t>(k)] * (x_te - station))));
    std::printf("  max |m' - target| on both walls: %.3e\n", worst);
    CHECK(worst <= 1e-14);

    // the cells: s_le at the LE split, s_K on both sides of the column, s_te at the TE split (VinokurExactCells)
    for (int j : {0, nj - 1}) {
        CHECK_NEAR(x(h.i_le + 1, j) - x(h.i_le, j), o.le_cell * chord, 1e-12);
        CHECK_NEAR(x(is, j) - x(is - 1, j), o.station_cell * chord, 1e-12);
        CHECK_NEAR(x(is + 1, j) - x(is, j), o.station_cell * chord, 1e-12);
        CHECK_NEAR(x(h.i_te, j) - x(h.i_te - 1, j), o.te_cell * chord, 1e-12);
    }
    // the walls on the plates, every column along theta (meridional law)
    double off = 0.0, lean = 0.0;
    for (int i = h.i_le; i <= h.i_te; ++i) {
        off = std::max(off, std::abs(y(i, 0) - x(i, 0) * std::tan(g)));
        off = std::max(off, std::abs(y(i, nj - 1) - pitch - x(i, nj - 1) * std::tan(g)));
        lean = std::max(lean, std::abs(x(i, 0) - x(i, nj - 1)));
    }
    CHECK(off <= 1e-14);
    CHECK(lean <= 1e-14);

    // without a station: ENIGMAgrid's single law (one Vinokur law over the splits), i_station = -1
    HGridOptions plain = o;
    plain.station.reset();
    const HGrid h0 = build_hgrid(s, plain);
    CHECK(h0.i_station == -1);
    const std::vector<double> u0 = m::vinokur_exact_cells(o.blade_nodes, x_te, o.le_cell * chord, o.te_cell * chord);
    double worst0 = 0.0;
    for (int k = 0; k < o.blade_nodes; ++k)
        worst0 = std::max(worst0, std::abs(h0.grid.block(0).at(h0.i_le + k, 0, 0)[0] - u0[static_cast<std::size_t>(k)] * x_te));
    CHECK(worst0 <= 1e-14);
    CHECK(std::abs(h0.grid.block(0).at(is, 0, 0)[0] - station) > 1e-3);  // the single law has no node there

    // refusals (section 6)
    CHECK(throws_invalid([&] { (void)build_hgrid(s, options(0.0)); }, "is not strictly between the splits"));
    CHECK(throws_invalid([&] { (void)build_hgrid(s, options(x_te)); }, "is not strictly between the splits"));
    CHECK(throws_invalid([&] { (void)build_hgrid(s, options(-0.1)); }, "is not strictly between the splits"));
    CHECK(throws_invalid([&] { (void)build_hgrid(s, options(kNaN)); }, "the station must be finite"));
    {
        HGridOptions q = o;
        q.station_nodes = 2;
        CHECK(throws_invalid([&] { (void)build_hgrid(s, q); }, "station_nodes must lie in [3, blade_nodes - 2]"));
        q.station_nodes = o.blade_nodes - 1;
        CHECK(throws_invalid([&] { (void)build_hgrid(s, q); }, "station_nodes must lie in [3, blade_nodes - 2]"));
    }
    for (const double cell : {0.0, -1e-3, kNaN}) {
        HGridOptions q = o;
        q.station_cell = cell;
        CHECK(throws_invalid([&] { (void)build_hgrid(s, q); }, "station_cell must be finite and > 0"));
    }
    {
        HGridOptions q = o;
        q.wall_law = WallLaw::ArcLength;
        CHECK(throws_invalid([&] { (void)build_hgrid(s, q); }, "a station needs the meridional wall law"));
    }
    {
        HGridOptions q = options(0.012);  // s_le + s_K = 0.014 > 0.012
        CHECK(throws_invalid([&] { (void)build_hgrid(s, q); }, "s_le + s_K"));
        HGridOptions r = options(x_te - 0.008);  // s_K + s_te = 0.009 > 0.008
        CHECK(throws_invalid([&] { (void)build_hgrid(s, r); }, "s_K + s_te"));
    }

    if (enigma::test::failures() == 0) std::printf("test_hgrid_station: all checks passed\n");
    return enigma::test::failures() == 0 ? 0 : 1;
}
