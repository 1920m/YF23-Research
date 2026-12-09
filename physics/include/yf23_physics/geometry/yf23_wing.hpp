#pragma once
// The YF-23 wing planform inputs, read from the specs file with their confidence class.
#include <yf23_physics/data/specs.hpp>
#include <yf23_physics/geometry/planform.hpp>

namespace yf23::geometry {

struct ClassedWingInput {
    TrapezoidalWingInput input;
    char shape_class;     // class of span, area and sweeps (shape-only values: chords, AR, MAC)
    char position_class;  // also includes the apex x (x positions such as mac_le_x)
};

ClassedWingInput yf23_wing_input(const data::Specs& specs);

}  // namespace yf23::geometry
