#ifndef slic3r_ManualSwapTowers_hpp_
#define slic3r_ManualSwapTowers_hpp_

#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "Point.hpp"

namespace Slic3r {

class BuildVolume;
class Model;
class ModelObject;

enum class SwapTowerRole { None, Before, After };

struct ManualSwapTrace {
    struct Layer {
        double z;
        std::optional<unsigned> last_tool;
    };
    struct Path {
        SwapTowerRole tower{SwapTowerRole::None};
        std::string name;
        double z{0};
        unsigned tool{0};
    };
    struct Swap {
        double z;
        unsigned from;
        unsigned to;
        std::optional<Path> before;
        std::optional<Path> after;
    };

    std::vector<Layer> layers;
    std::vector<Swap> swaps;
    std::optional<Path> last_path;
    void begin_layer(double z);
    void extrude(unsigned tool, SwapTowerRole tower, std::string_view name);
    void swap(unsigned from, unsigned to);
    std::string schedule() const;
    std::vector<std::string> validate(const Model &model) const;
};

bool is_manual_filament_swap(std::string_view gcode);
SwapTowerRole swap_tower_role(const ModelObject &object);

// The model uses plate-local coordinates and still contains any old towers.
// On success it receives a new pair, in PTA / models / PTB order.
std::string create_manual_swap_towers(Model &model, const BuildVolume &bed, const ManualSwapTrace &trace,
    double min_layer_height, double max_layer_height, double brim_clearance);

} // namespace Slic3r

#endif
