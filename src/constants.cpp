#include "constants.hpp"

#include <algorithm>
#include <iomanip>
#include <limits>
#include <sstream>

namespace ogk {

// ---- from ASSIGN statements

static int whole_number(const settings_t& assigned, const std::string& text)
{
    const auto constant = assigned.find(text);
    return to_number<int>(constant == assigned.end() ? text : constant->second);
}

static tensor_t identity(int n)
{
    tensor_t tensor{{n, n}, std::vector<real_t>(static_cast<size_t>(n) * n, 0)};
    for (int i = 0; i < n; ++i) tensor.values[static_cast<size_t>(i) * (n + 1)] = 1;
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

static tensor_t tensor_from(const settings_t& assigned, const std::string& text)
{
    if (is_call(text)) {
        const call_t call = to_call(text);
        if (call.name != "IDENTITY" || call.arguments.size() != 1) throw std::runtime_error("expected IDENTITY(n)");
        return identity(whole_number(assigned, call.arguments.front()));
    }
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
