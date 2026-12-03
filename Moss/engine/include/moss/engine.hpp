#pragma once
// Fachada del motor: carga los datos y atiende peticiones JSON.
//
// Petición:  {"id": <opcional>, "command": "<orden>", ...parámetros}
// Respuesta: {"id": <el mismo>, "ok": true, "result": {...}}  o  {"id": ..., "ok": false, "error": "..."}
//
// Órdenes: "version", "list", "spectrum", "temperature_scan", "fit", las del análisis de espectros experimentales
// ("prepare", "analyze", "refine", "compare", "identify") y las de la sesión del editor de componentes,
// "session_*" (ver docs/protocolo.md).
#include "moss/fingerprints.hpp"
#include "moss/isotope.hpp"
#include "moss/json.hpp"
#include "moss/material.hpp"

#include <map>
#include <memory>
#include <mutex>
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
    Json commandTemperatureScan(const Json& req) const;   // engine_thermal.cpp (Mössbauer 3D)
    Json commandSession(const std::string& cmd, const Json& req) const;   // engine_session.cpp

    // Análisis de espectros experimentales (engine_analysis.cpp)
    struct AnalysisRun;
    AnalysisRun runAnalysis(const Json& req) const;
    Json commandPrepare(const Json& req) const;
    Json commandAnalyze(const Json& req) const;
    Json commandRefine(const Json& req) const;
    Json commandCompare(const Json& req) const;
    Json commandIdentify(const Json& req) const;
    Json refine(const AnalysisRun& run, size_t model, size_t hypothesis) const;
    std::vector<analysis::Fingerprint> fingerprints(const Json& req) const;

    analysis::MaterialPhysics physics_;
    std::string fingerprintLibrary_;   // texto de data/fingerprints.txt

    // Sesiones del editor de componentes: estado que vive entre peticiones
    struct Session;
    Json sessionState(const Session& s) const;
    mutable std::mutex sessionMutex_;
    mutable std::map<int, std::shared_ptr<Session>> sessions_;
    mutable int nextSession_ = 1;

    std::string dataDir_;
    IsotopeLibrary isotopes_;
    MaterialLibrary materials_;
    ElementTable elements_;
};

} // namespace moss
