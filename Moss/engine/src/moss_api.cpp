#include "moss/moss_api.h"

#include "moss/engine.hpp"
#include "moss/json.hpp"

#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <memory>
#include <string>

#ifdef _WIN32
#  ifndef NOMINMAX
#    define NOMINMAX
#  endif
#  include <windows.h>
#else
#  include <dlfcn.h>
#endif

namespace fs = std::filesystem;

namespace {

thread_local std::string g_error;

struct Handle {
    std::string dataDir;
    std::unique_ptr<moss::Engine> engine;
};

/// Carpeta de la propia biblioteca (o del ejecutable, en la versión estática)
fs::path libraryDir() {
#ifdef _WIN32
    HMODULE module = nullptr;
    if (GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                           reinterpret_cast<LPCWSTR>(&libraryDir), &module)) {
        wchar_t buf[MAX_PATH];
        if (GetModuleFileNameW(module, buf, MAX_PATH) > 0) return fs::path(buf).parent_path();
    }
#else
    Dl_info info;
    if (dladdr(reinterpret_cast<void*>(&libraryDir), &info) && info.dli_fname)
        return fs::absolute(info.dli_fname).parent_path();
#endif
    return fs::current_path();
}

std::string findData(const char* given) {
    if (given && *given) return given;
    if (const char* env = std::getenv("MOSS_DATA")) return env;
    const fs::path dir = libraryDir();
    for (const fs::path& c : {dir / "data", dir / ".." / "data", dir / ".." / ".." / "data", dir / ".." / ".." / ".." / "data"})
        if (fs::exists(c / "isotopes.json")) return fs::canonical(c).string();
    throw std::runtime_error("no se encuentra la carpeta de datos (pásela a moss_create o defina MOSS_DATA)");
}

char* copy(const std::string& s) {
    char* out = static_cast<char*>(std::malloc(s.size() + 1));
    if (out) std::memcpy(out, s.c_str(), s.size() + 1);
    return out;
}

} // namespace

extern "C" {

MOSS_API const char* moss_version(void) { return moss::Engine::version(); }
MOSS_API const char* moss_last_error(void) { return g_error.c_str(); }

MOSS_API void* moss_create(const char* data_dir) {
    g_error.clear();
    try {
        auto h = std::make_unique<Handle>();
        h->dataDir = findData(data_dir);
        h->engine = std::make_unique<moss::Engine>(h->dataDir);
        return h.release();
    } catch (const std::exception& e) {
        g_error = e.what();
    } catch (...) {
        g_error = "error desconocido al crear el motor";
    }
    return nullptr;
}

MOSS_API void moss_destroy(void* engine) { delete static_cast<Handle*>(engine); }

MOSS_API char* moss_request(void* engine, const char* request_json) {
    if (!engine || !request_json) return nullptr;
    moss::Json response;
    try {
        response = static_cast<Handle*>(engine)->engine->handle(moss::Json::parse(request_json));
    } catch (const std::exception& e) {
        // JSON mal formado (handle no lanza nunca)
        response = moss::Json::object();
        response["ok"] = false;
        response["error"] = e.what();
    }
    try {
        return copy(response.dump());
    } catch (...) {
        return nullptr;
    }
}

MOSS_API void moss_free(char* text) { std::free(text); }

MOSS_API const char* moss_data_dir(void* engine) {
    return engine ? static_cast<Handle*>(engine)->dataDir.c_str() : "";
}

}
