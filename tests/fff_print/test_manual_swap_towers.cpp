#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "libslic3r/BuildVolume.hpp"
#include "libslic3r/ManualSwapTowers.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Slicing.hpp"

using namespace Slic3r;

namespace {
const BuildVolume bed({{0., 0.}, {300., 0.}, {300., 300.}, {0., 300.}}, 265.);

Model model_on_bed()
{
    Model model;
    ModelObject *tile = model.add_object("Tile", "", make_cylinder(20., 0.9));
    tile->add_instance()->set_offset(Vec3d(150., 150., 0.));
    return model;
}

void print_path(ManualSwapTrace &trace, unsigned tool)
{
    trace.extrude(tool, SwapTowerRole::None, "Tile");
}

std::vector<int> volume_tools(const ModelObject &tower)
{
    std::vector<int> tools;
    for (const auto *volume : tower.volumes)
        tools.push_back(volume->config.extruder());
    return tools;
}
}

TEST_CASE("Manual swap towers bracket intra-layer and boundary swaps", "[ManualSwapTowers]")
{
    Model model = model_on_bed();
    ManualSwapTrace trace;
    trace.begin_layer(0.2);
    print_path(trace, 0);
    trace.begin_layer(0.35);
    print_path(trace, 0);
    trace.swap(0, 1);
    print_path(trace, 1);
    trace.begin_layer(0.5);
    print_path(trace, 1);
    trace.begin_layer(0.7);
    trace.swap(1, 0);
    print_path(trace, 0);
    trace.begin_layer(0.9);
    print_path(trace, 0);

    REQUIRE(create_manual_swap_towers(model, bed, trace, 0.07, 0.30, 0.).empty());
    REQUIRE(model.objects.size() == 3);
    const ModelObject &pta = *model.objects.front();
    const ModelObject &ptb = *model.objects.back();
    CHECK(model.objects[1]->name == "Tile");
    CHECK(swap_tower_role(pta) == SwapTowerRole::After);
    CHECK(swap_tower_role(ptb) == SwapTowerRole::Before);
    const std::vector<int> both_tools{1, 2, 1};
    CHECK(volume_tools(pta) == both_tools);
    CHECK(volume_tools(ptb) == both_tools);
    CHECK(pta.volumes[0]->get_offset().z() * 2. == Catch::Approx(0.2));
    CHECK(ptb.volumes[0]->get_offset().z() * 2. == Catch::Approx(0.35));
    CHECK(pta.instance_bounding_box(0).size().x() == Catch::Approx(15.));
    CHECK(pta.instance_bounding_box(0).max.z() == Catch::Approx(0.7));
    CHECK(ptb.instance_bounding_box(0).max.z() == Catch::Approx(0.7));
    CHECK(pta.instances[0]->get_offset().x() >= 150.);
    CHECK(pta.instances[0]->get_offset().y() < 150.);
    CHECK((pta.instances[0]->get_offset() - ptb.instances[0]->get_offset()).norm() >= 27. - EPSILON);
    for (const ModelObject *tower : {&pta, &ptb}) {
        CHECK(tower->config.opt_serialize("fill_density") == "25%");
        CHECK(tower->config.opt_serialize("fill_pattern") == "rectilinear");
        CHECK(tower->config.opt_int("perimeters") == 2);
        CHECK(tower->config.opt_serialize("brim_type") == "outer_only");
        CHECK(tower->config.get().opt_float("brim_width") == Catch::Approx(3.));
    }

    SlicingParameters params;
    params.first_object_layer_height = 0.2;
    params.min_layer_height = 0.07;
    params.max_layer_height = 0.3;
    params.object_print_z_max = 0.7;
    params.object_shrinkage_compensation_z = 1.;
    const auto layers = generate_object_layers(params, pta.layer_height_profile.get());
    REQUIRE(layers.size() == 8);
    for (size_t i = 0; i < layers.size() / 2; ++i)
        CHECK(layers[2 * i + 1] == Catch::Approx(trace.layers[i].z));

    const auto after_position = pta.instances[0]->get_offset();
    const auto before_position = ptb.instances[0]->get_offset();
    REQUIRE(create_manual_swap_towers(model, bed, trace, 0.07, 0.30, 0.).empty());
    CHECK(model.objects.front()->instances[0]->get_offset().isApprox(after_position));
    CHECK(model.objects.back()->instances[0]->get_offset().isApprox(before_position));
}

TEST_CASE("Manual swap tower verification distinguishes skirt from the tower", "[ManualSwapTowers]")
{
    Model model = model_on_bed();
    ManualSwapTrace trace;
    trace.begin_layer(0.2);
    print_path(trace, 0);
    trace.swap(0, 1);
    print_path(trace, 1);
    REQUIRE(create_manual_swap_towers(model, bed, trace, 0.07, 0.30, 0.).empty());

    ManualSwapTrace final_slice;
    final_slice.begin_layer(0.2);
    final_slice.extrude(0, SwapTowerRole::Before, "PTB");
    final_slice.swap(0, 1);
    SECTION("the first printed path is a skirt") {
        final_slice.extrude(1, SwapTowerRole::None, "skirt");
        final_slice.extrude(1, SwapTowerRole::After, "PTA");
        const auto warnings = final_slice.validate(model);
        REQUIRE(warnings.size() == 1);
        CHECK(warnings[0].find("skirt") != std::string::npos);
    }
    SECTION("the first printed path is on PTA") {
        final_slice.extrude(1, SwapTowerRole::After, "PTA");
        CHECK(final_slice.validate(model).empty());
    }
}

TEST_CASE("Manual tower generation leaves unsupported plates untouched", "[ManualSwapTowers]")
{
    Model model = model_on_bed();
    ManualSwapTrace trace;
    trace.begin_layer(0.2);
    print_path(trace, 0);
    SECTION("there is no swap") {}
    SECTION("there are two swaps on one layer") {
        trace.swap(0, 1);
        print_path(trace, 1);
        trace.swap(1, 0);
        print_path(trace, 0);
    }
    CHECK_FALSE(create_manual_swap_towers(model, bed, trace, 0.07, 0.30, 0.).empty());
    CHECK(model.objects.size() == 1);
    CHECK(is_manual_filament_swap("; ignored\n FILAMENT_SWAP EXTRUDER_TEMP=220\n"));
    CHECK_FALSE(is_manual_filament_swap("; FILAMENT_SWAP EXTRUDER_TEMP=220\nFILAMENT_SWAP_TEST\n"));
}
