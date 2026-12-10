# Validation and verification tools: small programs that write result JSON with a meta block.
# They use yf23_physics and never modify it.
find_package(nlohmann_json CONFIG REQUIRED)

add_executable(gate0_measure_glb gate0_geometry/measure_glb.cpp)
target_link_libraries(gate0_measure_glb PRIVATE yf23_physics nlohmann_json::nlohmann_json)

add_executable(gate0_planform_values gate0_geometry/planform_values.cpp)
target_link_libraries(gate0_planform_values PRIVATE yf23_physics nlohmann_json::nlohmann_json)

add_executable(gate1_atmosphere_table gate1_atmosphere/atmosphere_table.cpp)
target_link_libraries(gate1_atmosphere_table PRIVATE yf23_physics nlohmann_json::nlohmann_json)

add_executable(gate2_rigid_body_report gate2_rigid_body/rigid_body_report.cpp)
target_link_libraries(gate2_rigid_body_report PRIVATE yf23_physics nlohmann_json::nlohmann_json)

add_executable(gate3_vlm_report gate3_vlm/vlm_report.cpp)
target_link_libraries(gate3_vlm_report PRIVATE yf23_physics nlohmann_json::nlohmann_json)

add_executable(gate4_panel_report gate4_panel/panel_report.cpp)
target_link_libraries(gate4_panel_report PRIVATE yf23_physics nlohmann_json::nlohmann_json)

add_executable(gate3_polhamus_validation gate3_vlm/polhamus_validation.cpp)
target_link_libraries(gate3_polhamus_validation PRIVATE yf23_physics nlohmann_json::nlohmann_json)

add_executable(gate1_table_check gate1_atmosphere/table_check.cpp)
target_link_libraries(gate1_table_check PRIVATE yf23_physics nlohmann_json::nlohmann_json)

add_executable(gate4_lifting_report gate4_panel/lifting_report.cpp)
target_link_libraries(gate4_lifting_report PRIVATE yf23_physics nlohmann_json::nlohmann_json)
