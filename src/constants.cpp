#include "constants.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

namespace ogk {

// ---- from ASSIGN statements

// A number, or the name of a constant that is one.
template<class Number>
static Number number_from(const settings_t& assigned, const std::string& text)
{
    if (text.starts_with('-')) return -number_from<Number>(assigned, trimmed(text.substr(1)));
    const auto constant = assigned.find(text);
    return to_number<Number>(constant == assigned.end() ? text : constant->second);
}

static tensor_t identity(int n)
{
    tensor_t tensor{{n, n}, std::vector<real_t>(static_cast<size_t>(n) * n, 0)};
    for (int i = 0; i < n; ++i) tensor.values[static_cast<size_t>(i) * (n + 1)] = 1;
    return tensor;
}

static tensor_t levi_civita()
{
    tensor_t tensor{{3, 3, 3}, {}};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) tensor.values.push_back(static_cast<real_t>((i - j) * (j - k) * (k - i) / 2));
    return tensor;
}

static tensor_t rotation_matrix(const std::array<double, 3>& degrees)
{
    std::array<double, 3> c, s;
    for (int axis = 0; axis < 3; ++axis) {
        const double angle = degrees[axis] * std::acos(-1.0) / 180;
        c[axis] = std::cos(angle);
        s[axis] = std::sin(angle);
    }
    tensor_t tensor{{3, 3}, {}};
    for (double x : {c[2] * c[1], c[2] * s[1] * s[0] - s[2] * c[0], c[2] * s[1] * c[0] + s[2] * s[0],
                     s[2] * c[1], s[2] * s[1] * s[0] + c[2] * c[0], s[2] * s[1] * c[0] - c[2] * s[0],
                     -s[1],       c[1] * s[0],                      c[1] * c[0]})
        tensor.values.push_back(std::abs(x) < 1e-12 ? 0 : static_cast<real_t>(x));        // cos(90 degrees) is exactly 0
    return tensor;
}

static tensor_t stacked(const std::vector<tensor_t>& rows)
{
    tensor_t tensor = rows.front();
    tensor.values.clear();
    tensor.shape.insert(tensor.shape.begin(), static_cast<int>(rows.size()));
    for (const tensor_t& row : rows) {
        if (row.shape != rows.front().shape) throw std::runtime_error("its rows have different lengths");
        tensor.values.insert(tensor.values.end(), row.values.begin(), row.values.end());
    }
    return tensor;
}

static tensor_t tensor_from(const settings_t& assigned, const std::string& text);

static tensor_t symmetric(const settings_t& assigned, const std::vector<std::string>& rows)
{
    const size_t n = rows.size();
    std::vector<std::vector<tensor_t>> matrix(n, std::vector<tensor_t>(n));
    for (size_t i = 0; i < n; ++i) {
        const std::vector<std::string> row = to_list(rows[i]);
        if (row.size() != n - i) throw std::runtime_error("SYMMETRIC needs the rows from the diagonal on");
        for (size_t j = i; j < n; ++j) matrix[i][j] = matrix[j][i] = tensor_from(assigned, row[j - i]);
    }
    std::vector<tensor_t> stacked_rows;
    for (const std::vector<tensor_t>& row : matrix) stacked_rows.push_back(stacked(row));
    return stacked(stacked_rows);
}

static tensor_t tensor_from_call(const settings_t& assigned, const call_t& call)
{
    const std::vector<std::string>& arguments = call.arguments;
    if (call.name == "IDENTITY" && arguments.size() == 1) return identity(number_from<int>(assigned, arguments[0]));
    if (call.name == "ROTATION_MATRIX" && arguments.size() == 3)
        return rotation_matrix({number_from<double>(assigned, arguments[0]), number_from<double>(assigned, arguments[1]),
                                number_from<double>(assigned, arguments[2])});
    if (call.name == "SYMMETRIC" && arguments.size() == 1) return symmetric(assigned, to_list(arguments[0]));
    throw std::runtime_error("expected IDENTITY(n), ROTATION_MATRIX(ax, ay, az) or SYMMETRIC(rows)");
}

static tensor_t tensor_from(const settings_t& assigned, const std::string& text)
{
    if (text == "LEVI_CIVITA") return levi_civita();
    if (is_call(text)) return tensor_from_call(assigned, to_call(text));
    if (!is_list(text)) return {{}, {to_number<real_t>(text)}};
    std::vector<tensor_t> rows;
    for (const std::string& row : to_list(text)) rows.push_back(tensor_from(assigned, row));
    return stacked(rows);
}

tensor_t read_tensor(const settings_t& assigned, const std::string& name)
{
    if (!assigned.contains(name)) throw std::runtime_error("no ASSIGN for " + name);
    try {
        return tensor_from(assigned, assigned.at(name));
    } catch (const std::exception& error) {
        throw std::runtime_error("ASSIGN " + name + ": " + error.what());
    }
}

values_t read_values(const settings_t& assigned)
{
    values_t values;
    for (const auto& [name, text] : assigned) values.emplace(name, read_tensor(assigned, name));
    return values;
}

void read_size(const settings_t& assigned, const std::string& name, int& size, int expected)
{
    read_constant(assigned, name, size);
    if (size != expected)
        throw std::runtime_error(name + " is " + std::to_string(size) + ", but the kernels were generated for " +
                                 std::to_string(expected));
}

// ---- for the kernels

std::vector<int> pattern_of(const tensor_t& tensor)
{
    if (tensor.shape.empty()) return {tensor.values.front() != 0};
    std::vector<real_t> sizes;        // the first entry of each size
    std::vector<int> pattern;
    for (real_t x : tensor.values) {
        if (x == 0 || std::abs(x) == 1) {
            pattern.push_back(static_cast<int>(x));
            continue;
        }
        size_t n = 0;
        while (n < sizes.size() && std::abs(sizes[n]) != std::abs(x)) ++n;
        if (n == sizes.size()) sizes.push_back(x);
        const int number = static_cast<int>(n) + 2;
        pattern.push_back(x == sizes[n] ? number : -number);
    }
    return pattern;
}

bool fits(const tensor_t& tensor, const std::vector<int>& pattern)
{
    if (tensor.values.size() != pattern.size()) return false;
    std::map<int, real_t> value_of{{0, real_t(0)}, {1, real_t(1)}};
    for (size_t i = 0; i < pattern.size(); ++i) {
        const real_t x = pattern[i] < 0 ? -tensor.values[i] : tensor.values[i];
        if (value_of.emplace(std::abs(pattern[i]), x).first->second != x) return false;
    }
    return true;
}

std::string entry_name(const std::string& name, const tensor_t& tensor, size_t entry)
{
    std::string indices;
    for (auto n = tensor.shape.rbegin(); n != tensor.shape.rend(); ++n) {
        indices = "_" + std::to_string(entry % *n) + indices;
        entry /= *n;
    }
    return name + indices;
}

std::string defines(const values_t& values)
{
    std::ostringstream text;
    text << std::setprecision(std::numeric_limits<real_t>::max_digits10);
    for (const auto& [name, tensor] : values)
        for (size_t i = 0; i < tensor.values.size(); ++i)
            text << "#define " << entry_name(name, tensor, i) << " ((real_t)" << tensor.values[i] << ")\n";
    return text.str();
}

}  // namespace ogk
