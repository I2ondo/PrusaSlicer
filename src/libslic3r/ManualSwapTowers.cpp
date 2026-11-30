#include "ManualSwapTowers.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <locale>
#include <sstream>

#include "BuildVolume.hpp"
#include "I18N.hpp"
#include "Model.hpp"
#include "ShortestPath.hpp"
#include "TriangleMesh.hpp"

namespace Slic3r {
namespace {
constexpr double radius = 7.5;
constexpr double clearance = 6.;
constexpr double tower_brim_width = 3.;
constexpr double z_tolerance = 0.0001;

std::string height_text(double z)
{
    std::ostringstream text;
    text.imbue(std::locale::classic());
    text << std::fixed << std::setprecision(4) << z;
    return text.str();
}

bool at_height(double a, double b) { return std::abs(a - b) < z_tolerance; }

struct TowerPositions {
    Vec2d after;
    Vec2d before;
};

std::optional<TowerPositions> place_towers(const Model &model, const BuildVolume &bed, double brim_clearance)
{
    const BoundingBoxf bounds = bed.bounding_volume2d();
    const Vec2d park{bounds.max.x() - 5., bounds.min.y() + 10.};
    const double occupied_radius = radius + tower_brim_width;
    const double spacing = 2. * occupied_radius + clearance;
    const TriangleMesh footprint = make_cylinder(occupied_radius, 1., PI / 24.);
    std::vector<BoundingBoxf> obstacles;
    Points model_centers;
    BoundingBoxf group;
    std::optional<Vec2d> existing_after, existing_before;

    for (const ModelObject *object : model.objects) {
        const SwapTowerRole role = swap_tower_role(*object);
        for (size_t i = 0; i < object->instances.size(); ++i) {
            if (role != SwapTowerRole::None) {
                auto &position = role == SwapTowerRole::After ? existing_after : existing_before;
                if (position)
                    return std::nullopt;
                position = to_2d(object->instances[i]->get_offset());
            } else {
                const auto box = object->instance_bounding_box(i);
                const BoundingBoxf obstacle{to_2d(box.min), to_2d(box.max)};
                obstacles.push_back(obstacle);
                if (object->printable && object->instances[i]->printable) {
                    group.merge(obstacle);
                    model_centers.push_back(scaled(obstacle.center()));
                }
            }
        }
    }
    if (!group.defined)
        return std::nullopt;

    const Vec2d front_right{group.max.x(), group.min.y()};
    const Vec2d group_center = group.center();
    auto fits = [&](const Vec2d &center, bool existing) {
        if (!existing && (center.x() < group_center.x() || center.y() > group_center.y()))
            return false;
        if ((center.array() - occupied_radius < bounds.min.array()).any() ||
            (center.array() + occupied_radius > bounds.max.array()).any() ||
            (center - park).norm() < occupied_radius + clearance)
            return false;
        for (const BoundingBoxf &obstacle : obstacles) {
            const Vec2d nearest = center.cwiseMax(obstacle.min).cwiseMin(obstacle.max);
            const double required_gap = existing ? 0. : clearance;
            if ((center - nearest).norm() < occupied_radius + brim_clearance + required_gap - EPSILON)
                return false;
        }
        if (bed.type() == BuildVolume::Type::Rectangle)
            return true;
        Transform3f position = Transform3f::Identity();
        position.translation() = Vec3f(float(center.x()), float(center.y()), 0.f);
        return bed.object_state(footprint.its, position, false) == BuildVolume::ObjectState::Inside;
    };

    if (existing_after && existing_before) {
        if (fits(*existing_after, true) && fits(*existing_before, true) &&
            (*existing_after - *existing_before).norm() >= 2. * occupied_radius - EPSILON)
            return TowerPositions{*existing_after, *existing_before};
        return std::nullopt;
    }

    std::optional<TowerPositions> best;
    double best_score = std::numeric_limits<double>::infinity();
    auto consider = [&](const Vec2d &after, const Vec2d &before, double layout_penalty) {
        if ((after - before).norm() < spacing - EPSILON ||
            !fits(after, bool(existing_after)) || !fits(before, bool(existing_before)))
            return;
        const double score = (after - front_right).norm() + 0.25 * (before - park).norm() + layout_penalty;
        if (score < best_score) {
            best = TowerPositions{after, before};
            best_score = score;
        }
    };
    const Vec2d east{spacing, 0.};
    const Vec2d south{0., -spacing};
    const double from_x = std::ceil(std::max(bounds.min.x() + occupied_radius, group_center.x()));
    const double to_y = std::min(bounds.max.y() - occupied_radius, group_center.y());
    for (double y = std::ceil(bounds.min.y() + occupied_radius); y <= to_y; y += 1.) {
        for (double x = from_x; x <= bounds.max.x() - occupied_radius; x += 1.) {
            const Vec2d center{x, y};
            if (existing_after)
                consider(*existing_after, center, 0.);
            else if (existing_before)
                consider(center, *existing_before, 0.);
            else {
                consider(center, center + east, 0.);
                consider(center, center + south, clearance);
            }
        }
    }
    if (existing_after || existing_before)
        return best;

    // Normal slicing chains object centers by proximity. Prefer a front-right
    // placement that also gives PTA / models / PTB without changing that chain.
    Points centers;
    centers.reserve(model_centers.size() + 2);
    centers.emplace_back();
    centers.insert(centers.end(), model_centers.begin(), model_centers.end());
    centers.emplace_back();
    auto respects_order = [&](const Vec2d &after, const Vec2d &before) {
        centers.front() = scaled(after);
        centers.back() = scaled(before);
        const auto order = chain_points(centers, nullptr);
        return order.front() == 0 && order.back() == centers.size() - 1;
    };
    if (best && respects_order(best->after, best->before))
        return best;

    // Try a pair straddling the model's front-right corner. Limit the
    // search to nearby free space and retain the compact pair as a fallback.
    std::vector<Vec2d> nearby;
    const double reach = 2. * spacing;
    const double start_x = std::ceil(std::max(from_x, front_right.x() - reach));
    const double start_y = std::ceil(std::max(bounds.min.y() + occupied_radius, front_right.y() - reach));
    for (double y = start_y; y <= std::min(to_y, front_right.y() + reach); y += 2.)
        for (double x = start_x; x <= std::min(bounds.max.x() - occupied_radius, front_right.x() + reach); x += 2.) {
            const Vec2d center{x, y};
            if (fits(center, false))
                nearby.push_back(center);
        }
    std::sort(nearby.begin(), nearby.end(), [&](const Vec2d &a, const Vec2d &b) {
        return (a - front_right).squaredNorm() < (b - front_right).squaredNorm();
    });
    double ordered_score = std::numeric_limits<double>::infinity();
    for (const Vec2d &after : nearby)
        for (const Vec2d &before : nearby) {
            const double score = (after - front_right).norm() + (before - front_right).norm();
            if (score >= ordered_score)
                break;
            if ((after - before).norm() < spacing - EPSILON ||
                (before - park).squaredNorm() >= (after - park).squaredNorm())
                continue;
            if (!best)
                best = TowerPositions{after, before};
            if (respects_order(after, before)) {
                ordered_score = score;
                best = TowerPositions{after, before};
            }
        }
    return best;
}

} // namespace

bool is_manual_filament_swap(std::string_view gcode)
{
    while (!gcode.empty()) {
        const size_t begin = gcode.find_first_not_of(" \t\r\n");
        if (begin == std::string_view::npos)
            return false;
        gcode.remove_prefix(begin);
        const size_t word_end = gcode.find_first_of(" \t\r\n;");
        if (gcode.substr(0, word_end) == "FILAMENT_SWAP")
            return true;
        const size_t end = gcode.find('\n');
        if (end == std::string_view::npos)
            return false;
        gcode.remove_prefix(end + 1);
    }
    return false;
}

SwapTowerRole swap_tower_role(const ModelObject &object)
{
    if (object.manual_swap_tower == "PTB") return SwapTowerRole::Before;
    if (object.manual_swap_tower == "PTA") return SwapTowerRole::After;
    return SwapTowerRole::None;
}

void ManualSwapTrace::begin_layer(double z) { layers.push_back({z, std::nullopt}); }

void ManualSwapTrace::extrude(unsigned tool, SwapTowerRole tower, std::string_view name)
{
    if (layers.empty())
        return;
    layers.back().last_tool = tool;
    // Most paths belong to the same object. Avoid copying its name on every path.
    if (!last_path || last_path->tower != tower || last_path->name != name)
        last_path = Path{tower, std::string(name), layers.back().z, tool};
    else {
        last_path->z = layers.back().z;
        last_path->tool = tool;
    }
    if (!swaps.empty() && !swaps.back().after)
        swaps.back().after = last_path;
}

void ManualSwapTrace::swap(unsigned from, unsigned to)
{
    if (!layers.empty() && from != to)
        swaps.push_back({layers.back().z, from, to, last_path, std::nullopt});
}

std::string ManualSwapTrace::schedule() const
{
    std::string text;
    for (const Swap &swap : swaps) {
        text += height_text(swap.z) + ":" + std::to_string(swap.from) + ">" + std::to_string(swap.to);
        text += "@" + (swap.before ? height_text(swap.before->z) : "-") + ";";
    }
    return text;
}

std::vector<std::string> ManualSwapTrace::validate(const Model &model) const
{
    std::vector<std::string> warnings;
    const auto actual = schedule();
    size_t before = 0, after = 0;
    bool changed = false;
    for (const ModelObject *object : model.objects) {
        const auto role = swap_tower_role(*object);
        if (role == SwapTowerRole::None)
            continue;
        if (role == SwapTowerRole::Before) before += object->instances.size();
        else after += object->instances.size();
        changed |= object->manual_swap_schedule != actual;
    }
    if (before + after == 0)
        return warnings;
    if (before != 1 || after != 1)
        warnings.emplace_back(_u8L("Manual Filament Swap: The plate needs one PTA and one PTB. Use Update Purge Towers to restore the pair."));
    if (changed)
        warnings.emplace_back(_u8L("Manual Filament Swap: The final slice added, removed, or moved a swap. Check the preview and update the towers."));
    for (const Swap &swap : swaps) {
        const std::string at = std::string(_u8L("Manual Filament Swap at Z ")) + height_text(swap.z) + " mm. ";
        if (!swap.before || swap.before->tower != SwapTowerRole::Before || swap.before->tool != swap.from)
            warnings.emplace_back(at + _u8L("Expected PTB before the swap. Last printed path: ") +
                (swap.before ? swap.before->name : _u8L("none")));
        if (!swap.after || swap.after->tower != SwapTowerRole::After || swap.after->tool != swap.to)
            warnings.emplace_back(at + _u8L("Expected PTA after the swap. First printed path: ") +
                (swap.after ? swap.after->name : _u8L("none")));
    }
    return warnings;
}

std::string create_manual_swap_towers(Model &model, const BuildVolume &bed, const ManualSwapTrace &trace,
    double min_layer_height, double max_layer_height, double brim_clearance)
{
    if (trace.swaps.empty())
        return _u8L("No filament swaps found on this plate.");

    std::vector<double> heights;
    std::vector<unsigned> after_tools, before_tools;
    std::vector<coordf_t> profile;
    double last_z = 0.;
    double last_height = 0.;
    const double last_swap_z = trace.swaps.back().z;
    for (const auto &layer : trace.layers) {
        if (layer.z > last_swap_z)
            break;
        if (!layer.last_tool)
            continue;
        const double height = layer.z - last_z;
        if (height < min_layer_height - z_tolerance || height > max_layer_height + z_tolerance)
            return _u8L("The purge towers cannot match this plate's layer heights.");
        if (profile.empty() || !at_height(height, last_height)) {
            if (!profile.empty()) {
                profile.push_back(last_z);
                profile.push_back(last_height);
            }
            profile.push_back(last_z);
            profile.push_back(height);
        }
        last_height = height;
        last_z = layer.z;
        heights.push_back(last_z);
        after_tools.push_back(*layer.last_tool);
        before_tools.push_back(*layer.last_tool);
    }
    if (heights.empty() || bed.max_print_height() + z_tolerance < last_z)
        return _u8L("The purge towers cannot match this plate's print height.");
    profile.push_back(last_z);
    profile.push_back(last_height);

    size_t previous_index = heights.size();
    size_t previous_ptb_index = heights.size();
    for (const auto &swap : trace.swaps) {
        const auto layer = std::lower_bound(heights.begin(), heights.end(), swap.z - z_tolerance);
        if (layer == heights.end() || !at_height(*layer, swap.z) || !swap.before || !swap.after)
            return _u8L("The purge towers cannot identify the layers around a filament swap.");
        const size_t index = size_t(layer - heights.begin());
        if (index == previous_index)
            return _u8L("Purge towers support only one filament swap at each Z height.");
        previous_index = index;
        const bool within_layer = at_height(swap.before->z, swap.z);
        if (!within_layer && (index == 0 || !at_height(heights[index - 1], swap.before->z)))
            return _u8L("The purge towers cannot match the layer before a filament swap.");
        const size_t ptb_index = within_layer ? index : index - 1;
        if (ptb_index == previous_ptb_index)
            return _u8L("Two filament swaps would need to print PTB on the same layer.");
        previous_ptb_index = ptb_index;
        before_tools[ptb_index] = swap.from;
        after_tools[index] = swap.to;
    }

    const auto positions = place_towers(model, bed, brim_clearance);
    if (!positions)
        return _u8L("Make room for two 15 mm purge towers at the front-right of the print. Leave 6 mm of clearance.");

    for (size_t i = model.objects.size(); i-- > 0;)
        if (swap_tower_role(*model.objects[i]) != SwapTowerRole::None)
            model.delete_object(i);

    const std::string expected = trace.schedule();
    auto append = [&](const char *name, const Vec2d &location, const std::vector<unsigned> &tools) {
        ModelObject *object = model.add_object();
        object->name = object->manual_swap_tower = name;
        object->manual_swap_schedule = expected;
        object->layer_height_profile.set(profile);
        object->config.set_key_value("fill_density", new ConfigOptionPercent(25.));
        object->config.set_key_value("fill_pattern", new ConfigOptionEnum<InfillPattern>(ipRectilinear));
        object->config.set("perimeters", 2);
        object->config.set("infill_every_layers", 1);
        object->config.set("automatic_infill_combination", false);
        object->config.set("solid_infill_every_layers", 0);
        object->config.set("bottom_solid_layers", 2);
        object->config.set("top_solid_layers", 0);
        object->config.set("bottom_solid_min_thickness", 0.);
        object->config.set("top_solid_min_thickness", 0.);
        object->config.set_key_value("brim_type", new ConfigOptionEnum<BrimType>(btOuterOnly));
        object->config.set("brim_width", tower_brim_width);
        object->config.set("brim_separation", 0.);
        for (size_t first = 0; first < tools.size();) {
            size_t end = first + 1;
            while (end < tools.size() && tools[end] == tools[first])
                ++end;
            const double bottom = first == 0 ? 0. : heights[first - 1];
            const double top = heights[end - 1];
            ModelVolume *volume = object->add_volume(make_cylinder(radius, top - bottom));
            volume->set_offset(volume->get_offset() + Vec3d(0., 0., bottom));
            volume->name = std::string(name) + " " + height_text(bottom) + "–" + height_text(top) + " mm";
            volume->config.set("extruder", int(tools[first] + 1));
            first = end;
        }
        object->add_instance()->set_offset(Vec3d(location.x(), location.y(), 0.));
        return object;
    };
    append("PTA", positions->after, after_tools);
    std::rotate(model.objects.begin(), model.objects.end() - 1, model.objects.end());
    append("PTB", positions->before, before_tools);
    return {};
}

} // namespace Slic3r
