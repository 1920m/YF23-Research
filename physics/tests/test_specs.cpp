// Gate 0 step 0.2: specs reader. Unit conversion and class handling.
#include <yf23_physics/data/specs.hpp>
#include <yf23_physics/geometry/yf23_wing.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <numbers>
#include <stdexcept>

using Catch::Matchers::WithinRel;
using yf23::data::Specs;

namespace {
// Exact decimal factors still round in binary: factor (<= 2 roundings), product (1), and the decimal
// reference (1): <= 4 * eps/2 ~ 4.4e-16, so 1e-15 is a safe bound.
constexpr double kRel = 1e-15;

const char* kJson = R"({
  "a": {
    "area_ft2": {"value": 950, "class": "B", "provenance": "published"},
    "sweep_deg": {"value": 40, "class": "B"},
    "mass_lb": {"value": 1000, "class": "C"},
    "thrust_lbf_each": {"value": 100, "class": "B"},
    "words_m": {"value": "not published", "class": "D"},
    "noclass_m": {"value": 1.0},
    "badclass_m": {"value": 1.0, "class": "E"},
    "nounit": {"value": 1.0, "class": "A"}
  }
})";
}  // namespace

TEST_CASE("[E] unit suffixes convert exactly to SI", "[specs]") {
    const auto s = Specs::from_string(kJson);
    CHECK_THAT(s.number("a/area_ft2").si, WithinRel(88.257888, kRel));
    CHECK_THAT(s.number("a/sweep_deg").si, WithinRel(40.0 * std::numbers::pi / 180.0, kRel));
    CHECK_THAT(s.number("a/mass_lb").si, WithinRel(453.59237, kRel));
    CHECK_THAT(s.number("a/thrust_lbf_each").si, WithinRel(444.82216152605, kRel));
    CHECK(s.number("a/area_ft2").cls == 'B');
    CHECK(s.number("a/area_ft2").provenance == "published");
}

TEST_CASE("[I] bad entries fail loudly", "[specs]") {
    const auto s = Specs::from_string(kJson);
    CHECK_THROWS_AS(s.number("a/missing_m"), std::runtime_error);
    CHECK_THROWS_AS(s.number("a/words_m"), std::runtime_error);
    CHECK_THROWS_AS(s.number("a/noclass_m"), std::runtime_error);
    CHECK_THROWS_AS(s.number("a/badclass_m"), std::runtime_error);
    CHECK_THROWS_AS(s.number("a/nounit"), std::runtime_error);
    CHECK_THROWS_AS(Specs::from_file("no/such/file.json"), std::runtime_error);
}

TEST_CASE("[P] a derived value inherits the weakest class", "[specs]") {
    CHECK(yf23::data::weakest({'B', 'C', 'A'}) == 'C');
    CHECK(yf23::data::weakest({'A'}) == 'A');
}

TEST_CASE("[R] the real specs file gives the audited YF-23 planform", "[specs][planform]") {
    const auto s = Specs::from_file(YF23_DATA_DIR "/yf23/yf23_specs.json");
    const auto in = yf23::geometry::yf23_wing_input(s);
    const yf23::geometry::TrapezoidalWing w(in.input);
    CHECK_THAT(w.root_chord(), WithinRel(12.2175468522219585552, 1e-13));
    CHECK_THAT(w.mac_le_x(), WithinRel(7.91731454659542017485, 1e-13));
    CHECK(in.shape_class == 'B');     // span, area, sweeps are class B
    CHECK(in.position_class == 'C');  // the apex x is measured off the FlightGear model
}
