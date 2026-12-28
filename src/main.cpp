// Runs any .code file:  ../output/main examples/ch.code
//
// Everything it makes from the file is kept in CACHE_PATH and used again
// (cache.hpp). That folder also gets a program for this solver only, to edit.
#include <exception>
#include <filesystem>
#include <iostream>
#include <stdexcept>

#include "backend.hpp"
#include "boundary.hpp"
#include "cache.hpp"
#include "code.hpp"
#include "constants.hpp"
#include "data.hpp"
#include "generator.hpp"
#include "generic_solver.hpp"
#include "grid.hpp"
#include "integrator.hpp"
#include "iomanager.hpp"
#include "start.hpp"

using namespace ogk;

void run(const std::filesystem::path& code_path)
{
    code_t                      code       = read_code(code_path);
    backend_t                   backend    = read_backend(code.settings);
    const data_t                data       = read_data(code.settings);
    const mesh_t                mesh       = read_mesh(code.settings);
    const boundaries_t          boundaries = read_boundaries(code.settings);
    const solverloop_t          loop       = read_solverloop(code.settings);
    const start_t               start      = from_initfields(code.initfields, data);
    const std::filesystem::path cache      = take(code.settings, "CACHE_PATH");
    require_all_taken(code.settings);

    update_cache(cache, code, mesh, pystencils);
    generic_solver_t solver(read_program(read_file(cache / "kernel.cl")),
                            load_kernels(cache, read_values(code.assigned), mesh, backend), mesh, backend, boundaries);

    // An interval of 0 means only at the end.
    const iomanager_t io(data);
    for (progress_t now = start(solver); ; now.advance(loop.dt)) {
        const bool last = loop.stop(solver, now);
        if (last || now.is_due(loop.ncheck)) io.check(solver, now);
        if (last || now.is_due(loop.nsave))  io.save(solver, now);
        if (last) break;
        loop.integrator(solver, loop.dt);
    }
}

int main(int argc, char** argv)
try {
    if (argc != 2) throw std::invalid_argument("usage: main FILE.code");
    run(argv[1]);
}
catch (const std::exception& error) {
    std::cerr << "error: " << error.what() << "\n";
    return 1;
}
