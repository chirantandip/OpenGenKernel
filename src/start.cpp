#include "start.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <stdexcept>

#include "vti.hpp"

namespace ogk {

// ---- one value for each component

// One value stands for all components.
static std::vector<real_t> for_components(const ndfield_t& field, const std::vector<real_t>& given)
{
    const int components = field.layout.components;
    const std::vector<real_t> values = given.size() == 1 ? std::vector<real_t>(components, given[0]) : given;
    if (values.size() != static_cast<size_t>(components))
        throw std::invalid_argument("INITFIELD " + field.name + " needs one value per component");

    const real_t total = std::accumulate(values.begin(), values.end(), real_t(0));
    const real_t rounding = 4 * components * std::numeric_limits<real_t>::epsilon();
    if (field.sum_to_one && std::abs(total - 1) > rounding)
        throw std::invalid_argument("INITFIELD " + field.name + ": the values of the components must sum to 1");
    return values;
}

// ---- uniform noise

static void subtract_mean(std::vector<real_t>& values)
{
    const real_t mean = std::accumulate(values.begin(), values.end(), real_t(0)) / values.size();
    for (real_t& value : values) value -= mean;
}

static ndarray_t noisy(const ndfield_t& field, const std::vector<real_t>& means, real_t amplitude, unsigned long seed)
{
    std::mt19937_64 random(seed);
    std::uniform_real_distribution<real_t> uniform(-amplitude, amplitude);
    std::vector<real_t> noise(means.size());
    ndarray_t values(field.layout);

    for_each_point(field.layout.points, [&](const index3_t& point) {
        for (real_t& x : noise) x = uniform(random);
        if (field.sum_to_one) subtract_mean(noise);
        for (int l = 0; l < field.layout.components; ++l) values(point, l) = means[l] + noise[l];
    });
    return values;
}

initfield_t from_noise(const std::vector<real_t>& means, real_t amplitude, unsigned long seed)
{
    return [=](ndfield_t& field, const mesh_t&) {
        field.upload(noisy(field, for_components(field, means), amplitude, seed));
        return std::optional<progress_t>();
    };
}

// ---- a sphere in the middle of the mesh

// Points are in the middle of their cells. Along an axis with one cell that is the centre, so on a 2D mesh the
// sphere is a circle.
static real_t distance_to_centre(const index3_t& point, const mesh_t& mesh)
{
    real_t squares = 0;
    for (int axis = 0; axis < 3; ++axis) {
        const real_t cells = point[axis] + real_t(0.5) - real_t(0.5) * mesh.points[axis];
        squares += cells * cells * mesh.spacing[axis] * mesh.spacing[axis];
    }
    return std::sqrt(squares);
}

initfield_t from_sphere(const std::vector<real_t>& inside, const std::vector<real_t>& outside, real_t radius,
                        real_t width)
{
    if (!(width > 0)) throw std::invalid_argument("sphere: the width must be larger than 0");
    return [=](ndfield_t& field, const mesh_t& mesh) {
        const std::vector<real_t> in = for_components(field, inside), out = for_components(field, outside);
        ndarray_t values(field.layout);
        for_each_point(field.layout.points, [&](const index3_t& point) {
            const real_t part = (1 - std::tanh((distance_to_centre(point, mesh) - radius) / width)) / 2;
            for (int l = 0; l < field.layout.components; ++l) values(point, l) = out[l] + (in[l] - out[l]) * part;
        });
        field.upload(values);
        return std::optional<progress_t>();
    };
}

// ---- round nuclei at random places

static real_t distance_between(const real3_t& a, const real3_t& b)
{
    return std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
}

// They keep `margin` to the ends of the mesh, and twice that to each other. An axis with one cell stays at its middle.
static std::vector<real3_t> random_places(int count, real_t margin, unsigned long seed, const mesh_t& mesh)
{
    std::mt19937_64 random(seed);
    std::uniform_real_distribution<real_t> uniform(0, 1);
    std::vector<real3_t> places;
    for (long tries = 0; places.size() < static_cast<size_t>(count); ++tries) {
        if (tries == 10000L * count) throw std::invalid_argument("nuclei: the mesh has no room for so many");
        real3_t place;
        for (int axis = 0; axis < 3; ++axis) {
            const real_t size = mesh.points[axis] * mesh.spacing[axis];
            if (mesh.points[axis] > 1 && size < 2 * margin)
                throw std::invalid_argument("nuclei: the mesh is too small");
            place[axis] = mesh.points[axis] == 1 ? size / 2 : margin + (size - 2 * margin) * uniform(random);
        }
        if (std::all_of(places.begin(), places.end(),
                        [&](const real3_t& other) { return distance_between(place, other) >= 2 * margin; }))
            places.push_back(place);
    }
    return places;
}

initfield_t from_nuclei(int count, real_t radius, real_t width, unsigned long seed)
{
    if (count < 1 || !(radius > 0) || !(width > 0))
        throw std::invalid_argument("nuclei: the count, the radius and the width must be larger than 0");
    return [=](ndfield_t& field, const mesh_t& mesh) {
        const int others = field.layout.components - 1;
        if (others < 1)
            throw std::invalid_argument("INITFIELD " + field.name + ": nuclei needs at least 2 components");
        const std::vector<real3_t> places = random_places(count, radius + 2 * width, seed, mesh);
        ndarray_t values(field.layout);
        for_each_point(field.layout.points, [&](const index3_t& point) {
            real3_t here;
            for (int axis = 0; axis < 3; ++axis) here[axis] = (point[axis] + real_t(0.5)) * mesh.spacing[axis];
            size_t nearest = 0;
            for (size_t n = 1; n < places.size(); ++n)
                if (distance_between(here, places[n]) < distance_between(here, places[nearest])) nearest = n;
            const real_t part = (1 - std::tanh((distance_between(here, places[nearest]) - radius) / width)) / 2;
            values(point, 0) = 1 - part;
            values(point, 1 + static_cast<int>(nearest) % others) = part;
        });
        field.upload(values);
        return std::optional<progress_t>();
    };
}

// ---- a saved field

initfield_t from_file(const std::filesystem::path& path)
{
    return [=](ndfield_t& field, const mesh_t& mesh) {
        const loaded_t loaded = load_vti(path, field.layout, mesh);
        field.upload(loaded.values);
        return loaded.progress;
    };
}

// ---- from a .code file

static std::vector<real_t> to_numbers(const std::string& list)
{
    std::vector<real_t> numbers;
    for (const std::string& number : to_list(list)) numbers.push_back(to_number<real_t>(number));
    return numbers;
}

static initfield_t noise(const std::vector<std::string>& arguments)
{
    if (arguments.size() != 3) throw std::runtime_error("noise needs (mean, amplitude, seed)");
    return from_noise(to_numbers(arguments[0]), to_number<real_t>(arguments[1]),
                      to_number<unsigned long>(arguments[2]));
}

static initfield_t sphere(const std::vector<std::string>& arguments)
{
    if (arguments.size() != 4) throw std::runtime_error("sphere needs (inside, outside, radius, width)");
    return from_sphere(to_numbers(arguments[0]), to_numbers(arguments[1]), to_number<real_t>(arguments[2]),
                       to_number<real_t>(arguments[3]));
}

static initfield_t nuclei(const std::vector<std::string>& arguments)
{
    if (arguments.size() != 4) throw std::runtime_error("nuclei needs (count, radius, width, seed)");
    return from_nuclei(to_number<int>(arguments[0]), to_number<real_t>(arguments[1]), to_number<real_t>(arguments[2]),
                       to_number<unsigned long>(arguments[3]));
}

options_t<initfield_maker_t> initfield_states{{"noise", noise}, {"sphere", sphere}, {"nuclei", nuclei}};

static initfield_t read_initfield(const std::string& field, const std::string& state, const data_t& data)
{
    const std::string step = "SOLVERLOOP_STEP:";
    if (state.starts_with(step))
        return from_file(data.file(field, to_number<long>(state.substr(step.size())), ".vti"));
    if (!is_call(state)) return from_file(state);
    const auto [name, arguments] = to_call(state);
    return choose(initfield_states, name)(arguments);
}

// Fields that were saved must all be from the same step.
static void agree(std::optional<progress_t>& run, const std::optional<progress_t>& field)
{
    if (run && field && run->step() != field->step())
        throw std::runtime_error("INITFIELD: fields from step " + std::to_string(run->step()) + " and from step " +
                                 std::to_string(field->step()));
    if (field) run = field;
}

// A run that continues with only some of its fields is hardly ever wanted.
static void warn_if_not_continued(const solver_t& solver, const std::set<std::string>& continued)
{
    for (const auto& [value, rate] : solver.evolved())
        if (!continued.empty() && !continued.contains(value.name))
            std::cerr << "warning: other fields continue from a saved step, but " << value.name
                      << " does not; it needs its own INITFIELD\n";
}

start_t from_initfields(const settings_t& initfields, const data_t& data)
{
    std::map<std::string, initfield_t> states;
    for (const auto& [field, value] : initfields) states[field] = read_initfield(field, value, data);
    return [=](solver_t& solver) {
        std::optional<progress_t> progress;
        std::set<std::string> continued;
        for (const auto& [field, set] : states) {
            const std::optional<progress_t> saved = set(solver.input(field), solver.mesh);
            agree(progress, saved);
            if (saved) continued.insert(field);
        }
        warn_if_not_continued(solver, continued);
        return progress.value_or(progress_t());
    };
}

}  // namespace ogk
