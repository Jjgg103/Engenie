// moss_cli: motor Mössbauer como ejecutable que habla JSON.
//
//   moss_cli [--data DIR] [--pretty]            una petición JSON por línea en stdin, una respuesta
//                                               JSON por línea en stdout (proceso permanente)
//   moss_cli [--data DIR] [--pretty] archivo     el archivo tiene una petición o una lista de ellas
//
// La carpeta de datos (isotopes.json, materials.json, elements.json) se busca en --data, en
// $MOSS_DATA y en data/, ../data y ../../data junto al ejecutable.
// {"command": "quit"} termina el modo permanente.
#include "moss/engine.hpp"
#include "moss/json.hpp"

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <memory>
#include <string>

#ifdef _WIN32
#  ifndef NOMINMAX
#    define NOMINMAX
#  endif
#  include <windows.h>
#endif

namespace fs = std::filesystem;

namespace {

fs::path executableDir(const char* argv0) {
#ifdef _WIN32
    wchar_t buf[MAX_PATH];
    if (GetModuleFileNameW(nullptr, buf, MAX_PATH) > 0) return fs::path(buf).parent_path();
#else
    std::error_code ec;
    fs::path p = fs::read_symlink("/proc/self/exe", ec);
    if (!ec) return p.parent_path();
#endif
    return fs::absolute(argv0).parent_path();
}

std::string findData(const std::string& given, const char* argv0) {
    if (!given.empty()) return given;
    if (const char* env = std::getenv("MOSS_DATA")) return env;
    const fs::path exe = executableDir(argv0);
    for (const fs::path& c : {exe / "data", exe / ".." / "data", exe / ".." / ".." / "data"})
        if (fs::exists(c / "isotopes.json")) return fs::canonical(c).string();
    throw std::runtime_error("no se encuentra la carpeta de datos (use --data o MOSS_DATA)");
}

void emit(const moss::Json& j, bool pretty) {
    std::fputs(j.dump(pretty ? 1 : -1).c_str(), stdout);
    std::fputc('\n', stdout);
    std::fflush(stdout);
}

moss::Json errorResponse(const std::string& msg) {
    moss::Json r = moss::Json::object();
    r["ok"] = false;
    r["error"] = msg;
    return r;
}

} // namespace

int main(int argc, char** argv) {
    std::string dataDir, file;
    bool pretty = false;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--data" && i + 1 < argc) dataDir = argv[++i];
        else if (a == "--pretty") pretty = true;
        else if (a == "--help" || a == "-h") {
            std::puts("moss_cli [--data DIR] [--pretty] [peticion.json]");
            return 0;
        } else file = a;
    }

    std::unique_ptr<moss::Engine> engine;
    try {
        engine = std::make_unique<moss::Engine>(findData(dataDir, argv[0]));
    } catch (const std::exception& e) {
        emit(errorResponse(std::string("no se pudo iniciar el motor: ") + e.what()), pretty);
        return 1;
    }

    if (!file.empty()) {
        try {
            const moss::Json req = moss::Json::parseFile(file);
            if (req.isArray()) {
                moss::Json all = moss::Json::array();
                for (const auto& r : req.asArray()) all.push_back(engine->handle(r));
                emit(all, pretty);
            } else {
                emit(engine->handle(req), pretty);
            }
        } catch (const std::exception& e) {
            emit(errorResponse(e.what()), pretty);
            return 1;
        }
        return 0;
    }

    std::string line;
    while (std::getline(std::cin, line)) {
        if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
        moss::Json req;
        try {
            req = moss::Json::parse(line);
        } catch (const std::exception& e) {
            emit(errorResponse(e.what()), pretty);
            continue;
        }
        if (req.string("command", "") == "quit") break;
        emit(engine->handle(req), pretty);
    }
    return 0;
}
