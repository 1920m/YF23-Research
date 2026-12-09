#include <yf23_physics/geometry/yf23_wing.hpp>

namespace yf23::geometry {

ClassedWingInput yf23_wing_input(const data::Specs& specs) {
    const auto b = specs.number("dimensions/span_m");
    const auto S = specs.number("dimensions/wing_area_ft2");
    const auto le = specs.number("wing/le_sweep_deg");
    const auto te = specs.number("wing/te_sweep_deg");
    const auto apex = specs.number("wing/derived_wing/apex_x_m");
    const char shape = data::weakest({b.cls, S.cls, le.cls, te.cls});
    return {{b.si, S.si, le.si, te.si, apex.si}, shape, data::weakest({shape, apex.cls})};
}

}  // namespace yf23::geometry
