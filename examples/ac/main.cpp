// allen_cahn_multiphase: a program for this solver only. ../output/main made it, but does
// not use it. It is yours to edit: an edited file is never overwritten.
//
// main.hpp has its constants and fields, main.tpp how they are computed. All the
// rest is in inc/ and in the library made from src/. CMakeLists.txt shows how to
// compile it. Start it where you start ../output/main, because the paths in
// code.code are relative to that.
#include <exception>
#include <iostream>

#include "boundary.hpp"
#include "cache.hpp"
#include "code.hpp"
#include "data.hpp"
#include "grid.hpp"
#include "hpcbackend.hpp"
#include "integrator.hpp"
#include "output.hpp"
#include "start.hpp"

#include "main.hpp"

void run()
{
    code_t             code       = read_code(cache_path / "code.code");
    const data_t       data       = read_data(code.settings);
    const mesh_t       mesh       = read_mesh(code.settings);
    backend_t          backend    = read_backend(code.settings, mesh);
    const boundaries_t boundaries = read_boundaries(code.settings);
    const solverloop_t loop       = read_solverloop(code.settings);
    const start_t      start      = from_initfields(code.initfields, data);
    const constants_t  constants  = read_constants(code.assigned);
    take(code.settings, "CACHE_PATH");        // only ../output/main uses it
    require_all_taken(code.settings);
    require_options(cache_path, code);

    allen_cahn_multiphase_t solver(constants, mesh, backend, boundaries);

    const advance_t advance = loop.integrator(solver);
    // An interval of 0 means only at the end.
    for (progress_t now = start(solver); ; now.advance(loop.dt)) {
        const bool last = loop.stop(solver, now);
        if (last || now.is_due(loop.ncheck)) check(solver, now);
        if (last || now.is_due(loop.nsave))  save(solver, now, data);
        if (last) break;
        advance(loop.dt);
    }
}

int main()
try {
    run();
}
catch (const std::exception& error) {
    std::cerr << "error: " << error.what() << "\n";
    return 1;
}
