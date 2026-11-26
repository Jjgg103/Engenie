#pragma once
// Fachada del motor: carga los datos y atiende peticiones JSON.
//
// Petición:  {"id": <opcional>, "command": "<orden>", ...parámetros}
// Respuesta: {"id": <el mismo>, "ok": true, "result": {...}}  o  {"id": ..., "ok": false, "error": "..."}
//
// Órdenes: "version", "list", "spectrum", "fit" (ver docs/protocolo.md).
#include "moss/isotope.hpp"
#include "moss/json.hpp"
#include "moss/material.hpp"

#include <string>

namespace moss {

class Engine {
public:
    /// dataDir: carpeta con isotopes.json, materials.json y elements.json.
    explicit Engine(const std::string& dataDir);

    /// Nunca lanza: los errores van en la respuesta.
    Json handle(const Json& request) const;

    const IsotopeLibrary& isotopes() const { return isotopes_; }
    const MaterialLibrary& materials() const { return materials_; }
    const ElementTable& elements() const { return elements_; }

    static const char* version();

private:
    Json commandList() const;
    Json commandSpectrum(const Json& req) const;
    Json commandFit(const Json& req) const;   // engine_fit.cpp

    std::string dataDir_;
    IsotopeLibrary isotopes_;
    MaterialLibrary materials_;
    ElementTable elements_;
};

} // namespace moss
