#include "start.hpp"

#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <stdexcept>

#include "vti.hpp"

namespace ogk {

// ---- uniform noise

static void require_means_fit(const ndfield_t& field, const std::vector<real_t>& means)
{
    const int components = field.layout.components;
    if (means.size() != static_cast<size_t>(components))
        throw std::invalid_argument(field.name + " needs one mean per component");

    const real_t total = std::accumulate(means.begin(), means.end(), real_t(0));
    const real_t rounding = 4 * components * std::numeric_limits<real_t>::epsilon();
    if (field.sum_to_one && std::abs(total - 1) > rounding)
        throw std::invalid_argument("the means of " + field.name + " must sum to 1");
}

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
        const std::vector<real_t> all =
            means.size() == 1 ? std::vector<real_t>(field.layout.components, means[0]) : means;
        require_means_fit(field, all);
        field.upload(noisy(field, all, amplitude, seed));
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

static initfield_t noise(const std::vector<std::string>& arguments)
{
    if (arguments.size() != 3) throw std::runtime_error("noise needs (mean, amplitude, seed)");
    std::vector<real_t> means;
    for (const std::string& mean : to_list(arguments[0])) means.push_back(to_number<real_t>(mean));
    return from_noise(means, to_number<real_t>(arguments[1]), to_number<unsigned long>(arguments[2]));
}

options_t<initfield_maker_t> initfield_states{{"noise", noise}};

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

start_t from_initfields(const settings_t& initfields, const data_t& data)
{
    std::map<std::string, initfield_t> states;
    for (const auto& [field, value] : initfields) states[field] = read_initfield(field, value, data);
    return [=](solver_t& solver) {
        std::optional<progress_t> progress;
        for (const auto& [field, set] : states) agree(progress, set(solver.input(field), solver.mesh));
        return progress.value_or(progress_t());
    };
}

}  // namespace ogk
