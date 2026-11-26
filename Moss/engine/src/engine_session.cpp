// Sesión del editor de componentes (como editor.py de Interactive_Moss): el motor guarda el modelo,
// los datos, la línea base y las restricciones entre peticiones, y la interfaz solo envía lo que
// cambia al mover un control. Cada orden que cambia el estado es atómica: si el modelo resultante
// no se puede calcular, la sesión se queda como estaba y la respuesta trae el error.
//
//   session_open       {model, data?, baseline?}            → id y estado
//   session_load       {como refine}                        refina un candidato del análisis y abre la sesión
//   session_state      {session}                            → estado
//   session_set        {session, values?, model?, baseline?} cambia valores (rutas) o el modelo entero
//   session_constrain  {session, constraints}               sustituye las restricciones
//   session_fit        {session, parameters, baseline?, options?}  ajusta y guarda el resultado
//   session_add        {session, layer} | {session, layer_index, site}  añade una capa o un sitio
//   session_remove     {session, layer_index, site_index?}  quita una capa o un sitio
//   session_restore    {session}                            vuelve al modelo y la línea base de la apertura
//   session_close      {session}
#include "moss/engine.hpp"
#include "moss/json_path.hpp"

#include <cmath>
#include <optional>
#include <stdexcept>

namespace moss {

struct Engine::Session {
    int id = 0;
    Json model;        // petición de spectrum, con sus "constraints"
    Json original;     // el de la apertura
    Json data;         // {"counts": […], "sigma": […]} o null
    double baseline[4] = {0.0, 0.0, 0.0, 0.0};   // cuentas fuera de resonancia, pendiente, curvatura, fondo
    double originalBaseline[4] = {0.0, 0.0, 0.0, 0.0};
    int fitted = 0;    // parámetros con error del último ajuste (grados de libertad)
};

namespace {

std::vector<double> sigmaOf(const Json& data, const std::vector<double>& y) {
    if (const Json* s = data.find("sigma")) return s->asNumbers();
    std::vector<double> sigma;
    for (double n : y) sigma.push_back(std::sqrt(std::max(n, 1.0)));
    return sigma;
}

/// Intensidad normalizada a 1 fuera de resonancia de una respuesta de spectrum (o de una curva de
/// un sitio, que ya lo está), en los puntos de los datos: plegados o canales.
std::vector<double> pick(const Json& curve, bool channels, const char* field) {
    return (channels ? curve["channels"][field] : curve[field]).asNumbers();
}

std::string joinPath(const std::vector<std::string>& tokens) {
    std::string out;
    for (const auto& t : tokens) {
        out += '/';
        for (char c : t) out += c == '~' ? std::string("~0") : c == '/' ? std::string("~1") : std::string(1, c);
    }
    return out;
}

/// La ruta tras quitar la capa `layer` (site < 0) o el sitio `site` de la capa `layer`: nada si
/// apuntaba dentro de lo quitado; con el índice corrido si apuntaba a una posterior.
std::optional<JsonPath> renumber(const JsonPath& p, int layer, int site) {
    std::vector<std::string> t = p.tokens();
    if (t.size() < 2 || t[0] != "layers") return p;
    const int l = std::stoi(t[1]);
    if (site < 0) {
        if (l == layer) return std::nullopt;
        if (l > layer) t[1] = std::to_string(l - 1);
        return JsonPath(joinPath(t));
    }
    if (l != layer || t.size() < 4 || t[2] != "sites") return p;
    const int k = std::stoi(t[3]);
    if (k == site) return std::nullopt;
    if (k > site) t[3] = std::to_string(k - 1);
    return JsonPath(joinPath(t));
}

Json withoutIndex(const Json& array, size_t index) {
    Json::Array a = array.asArray();
    if (index >= a.size()) throw std::runtime_error("índice fuera de la lista");
    a.erase(a.begin() + long(index));
    return Json(a);
}

std::vector<Constraint> constraintsOf(const Json& model) {
    return model.find("constraints") ? parseConstraints(model["constraints"], model) : std::vector<Constraint>{};
}

} // namespace

Json Engine::sessionState(const Session& s) const {
    Json req = s.model;
    req["per_site"] = true;
    req["per_layer"] = false;
    const Json r = commandSpectrum(req);
    double electronic = 0.0;
    for (const auto& l : r["layer_info"].asArray()) electronic += l["electronic_thickness"].asNumber();
    const double norm = std::exp(electronic);

    // Los puntos de los datos: plegados o, si los datos son los canales sin plegar, los canales
    bool channels = false;
    std::vector<double> y;
    if (!s.data.isNull()) {
        y = s.data["counts"].asNumbers();
        if (y.size() != r["intensity"].size()) {
            if (r.contains("channels") && y.size() == r["channels"]["intensity"].size()) channels = true;
            else throw std::runtime_error("sesión: hay " + std::to_string(y.size()) + " datos y el modelo da " +
                                          std::to_string(r["intensity"].size()) + " puntos");
        }
    }
    const std::vector<double> v = pick(r, channels, "velocity");
    std::vector<double> I = pick(r, channels, "intensity");
    for (double& x : I) x *= norm;

    Json model = s.model;
    applyConstraints(constraintsOf(s.model), model);

    Json out = Json::object();
    out["session"] = s.id;
    out["model"] = model;
    out["constraints"] = s.model.find("constraints") ? s.model["constraints"] : Json::array();
    Json bl = Json::object();
    bl["counts"] = s.baseline[0];
    bl["slope"] = s.baseline[1];
    bl["curvature"] = s.baseline[2];
    bl["background"] = s.baseline[3];
    out["baseline"] = bl;
    out["layer_info"] = r["layer_info"];

    Json spec = Json::object();
    spec["velocity"] = Json(v);
    spec["intensity"] = Json(I);   // 1 fuera de resonancia
    Json sites = Json::array();
    for (const auto& layer : r["sites"].asArray()) {
        Json one = Json::array();
        for (const auto& curve : layer.asArray()) one.push_back(Json(pick(curve, channels, "intensity")));
        sites.push_back(one);
    }
    spec["sites"] = sites;         // sites[capa][sitio], cada uno solo y normalizado
    spec["unfolded"] = channels;

    if (!y.empty()) {
        const std::vector<double> sigma = sigmaOf(s.data, y);
        std::vector<double> fit(y.size()), normalized(y.size()), residual(y.size());
        double chi2 = 0.0;
        for (size_t i = 0; i < y.size(); ++i) {
            const double b = s.baseline[0] * (1.0 + s.baseline[1] * v[i] + s.baseline[2] * v[i] * v[i]);
            fit[i] = b * ((1.0 - s.baseline[3]) * I[i] + s.baseline[3]);
            normalized[i] = b != 0.0 ? y[i] / b : 0.0;
            residual[i] = (y[i] - fit[i]) / sigma[i];
            chi2 += residual[i] * residual[i];
        }
        const double dof = double(y.size()) - double(std::max(s.fitted, 1));
        spec["counts"] = Json(y);
        spec["data"] = Json(normalized);   // datos en la escala de intensity
        spec["fit"] = Json(fit);           // en cuentas
        spec["residuals"] = Json(residual);
        out["chi2"] = chi2;
        out["dof"] = dof;
        out["chi2_reduced"] = dof > 0 ? chi2 / dof : 0.0;
    }
    out["spectrum"] = spec;
    return out;
}

Json Engine::commandSession(const std::string& cmd, const Json& req) const {
    if (cmd == "session_load") {
        // El "cargar" del editor de Interactive_Moss: refina un candidato del análisis y abre una
        // sesión con el resultado (modelo, datos y línea base)
        const Json r = commandRefine(req);
        Json open = Json::object();
        open["command"] = "session_open";
        open["model"] = r["model"];
        open["data"] = r["data"];
        open["baseline"] = r["baseline"];
        Json state = commandSession("session_open", open);
        {
            // Los grados de libertad del estado: los parámetros del refinamiento
            std::lock_guard<std::mutex> lock(sessionMutex_);
            Session& s = *sessions_.at(state["session"].asInt());
            s.fitted = int(r["parameters_count"].asNumber());
            state = sessionState(s);
        }
        Json refinement = r;
        refinement.erase("model");
        refinement.erase("data");
        state["refinement"] = refinement;
        return state;
    }
    std::lock_guard<std::mutex> lock(sessionMutex_);

    if (cmd == "session_open") {
        auto s = std::make_shared<Session>();
        s->model = req["model"];
        if (!s->model.isObject()) throw std::runtime_error("session_open: \"model\" debe ser la petición de spectrum");
        s->model.erase("command");
        if (const Json* d = req.find("data")) {
            s->data = *d;
            const std::vector<double> y = s->data["counts"].asNumbers();
            if (const Json* sg = s->data.find("sigma"))
                if (sg->size() != y.size()) throw std::runtime_error("session_open: data.sigma debe tener un valor por dato");
        }
        const Json bl = req.find("baseline") ? req["baseline"] : Json::object();
        s->baseline[1] = bl.number("slope", 0.0);
        s->baseline[2] = bl.number("curvature", 0.0);
        s->baseline[3] = bl.number("background", 0.0);
        if (const Json* c = bl.find("counts")) {
            s->baseline[0] = c->asNumber();
        } else if (!s->data.isNull()) {
            // Línea base por mínimos cuadrados con el modelo de partida
            s->baseline[0] = 1.0;
            const Json st = sessionState(*s);
            const std::vector<double> y = s->data["counts"].asNumbers(), m = st["spectrum"]["fit"].asNumbers();
            const std::vector<double> sigma = sigmaOf(s->data, y);
            double num = 0.0, den = 0.0;
            for (size_t i = 0; i < y.size(); ++i) {
                num += y[i] * m[i] / (sigma[i] * sigma[i]);
                den += m[i] * m[i] / (sigma[i] * sigma[i]);
            }
            if (!(den > 0.0)) throw std::runtime_error("session_open: no se puede estimar la línea base");
            s->baseline[0] = num / den;
        } else {
            s->baseline[0] = 1.0;
        }
        constraintsOf(s->model);   // comprueba las restricciones
        s->id = nextSession_;
        s->original = s->model;
        std::copy(s->baseline, s->baseline + 4, s->originalBaseline);
        Json state = sessionState(*s);   // falla aquí si el modelo no se puede calcular
        ++nextSession_;
        sessions_[s->id] = s;
        return state;
    }

    const int id = req["session"].asInt();
    auto it = sessions_.find(id);
    if (it == sessions_.end()) throw std::runtime_error("no hay ninguna sesión " + std::to_string(id));
    Session& s = *it->second;

    if (cmd == "session_close") {
        sessions_.erase(it);
        Json out = Json::object();
        out["closed"] = id;
        return out;
    }
    if (cmd == "session_state") return sessionState(s);

    // Las órdenes que cambian el estado trabajan sobre una copia y solo la guardan si se puede calcular
    Session next = s;
    Json extra = Json::object();

    if (cmd == "session_set") {
        if (const Json* m = req.find("model")) {
            Json model = *m;
            model.erase("command");
            if (!model.contains("constraints") && next.model.contains("constraints"))
                model["constraints"] = next.model["constraints"];
            next.model = model;
        }
        if (const Json* values = req.find("values"))
            for (const auto& [path, value] : values->asObject()) {
                const JsonPath p(path);
                for (const auto& c : constraintsOf(next.model))
                    if (c.target == p)
                        throw std::runtime_error("session_set: " + path + " está restringido a " + c.reference.text());
                p.read(next.model);
                p.write(next.model, value.asNumber());
            }
        if (const Json* bl = req.find("baseline")) {
            next.baseline[0] = bl->number("counts", next.baseline[0]);
            next.baseline[1] = bl->number("slope", next.baseline[1]);
            next.baseline[2] = bl->number("curvature", next.baseline[2]);
            next.baseline[3] = bl->number("background", next.baseline[3]);
        }
    } else if (cmd == "session_constrain") {
        const Json& list = req["constraints"];
        parseConstraints(list, next.model);
        next.model["constraints"] = list;
    } else if (cmd == "session_fit") {
        if (next.data.isNull()) throw std::runtime_error("session_fit: la sesión no tiene datos");
        Json f = Json::object();
        f["command"] = "fit";
        f["model"] = next.model;
        f["data"] = next.data;
        f["parameters"] = req["parameters"];
        Json bl = req.find("baseline") ? req["baseline"] : Json::object();
        bl["counts"] = next.baseline[0];
        if (!bl.contains("slope")) bl["slope"] = next.baseline[1];
        if (!bl.contains("curvature")) bl["curvature"] = next.baseline[2];
        if (!bl.contains("background")) bl["background"] = next.baseline[3];
        f["baseline"] = bl;
        if (const Json* o = req.find("options")) f["options"] = *o;
        const Json r = commandFit(f);
        next.model = r["model"];
        next.baseline[0] = r["baseline"]["counts"].asNumber();
        next.baseline[1] = r["baseline"]["slope"].asNumber();
        next.baseline[2] = r["baseline"]["curvature"].asNumber();
        next.baseline[3] = r["baseline"]["background"].asNumber();
        next.fitted = 0;
        for (const auto& p : r["parameters"].asArray()) next.fitted += p.find("error") ? 1 : 0;
        Json summary = Json::object();
        for (const char* k : {"converged", "reason", "iterations", "evaluations", "chi2", "dof", "chi2_reduced",
                              "edm", "errors", "parameters", "constrained", "correlation", "warnings"})
            summary[k] = r[k];
        extra["fit"] = summary;
    } else if (cmd == "session_add") {
        Json& layers = next.model["layers"];
        if (const Json* site = req.find("site")) {
            const size_t l = size_t(req["layer_index"].asInt());
            if (l >= layers.size()) throw std::runtime_error("session_add: no hay capa " + std::to_string(l));
            Json& layer = layers.at(l);
            if (!layer.contains("sites")) layer["sites"] = Json::array();
            layer["sites"].push_back(*site);
            extra["added"] = "/layers/" + std::to_string(l) + "/sites/" + std::to_string(layer["sites"].size() - 1);
        } else {
            layers.push_back(req["layer"]);
            extra["added"] = "/layers/" + std::to_string(layers.size() - 1);
        }
    } else if (cmd == "session_remove") {
        const int l = req["layer_index"].asInt();
        const int k = req.find("site_index") ? req["site_index"].asInt() : -1;
        Json& layers = next.model["layers"];
        if (l < 0 || size_t(l) >= layers.size()) throw std::runtime_error("session_remove: no hay capa " + std::to_string(l));
        if (k < 0) {
            if (layers.size() == 1) throw std::runtime_error("session_remove: no se puede quitar la única capa");
            layers = withoutIndex(layers, size_t(l));
        } else {
            Json& layer = layers.at(size_t(l));
            if (!layer.contains("sites") || size_t(k) >= layer["sites"].size())
                throw std::runtime_error("session_remove: la capa " + std::to_string(l) + " no tiene sitio " + std::to_string(k));
            layer["sites"] = withoutIndex(layer["sites"], size_t(k));
        }
        // Las restricciones de lo quitado desaparecen; las de lo posterior cambian de índice
        std::vector<Constraint> kept;
        for (const auto& c : constraintsOf(s.model)) {
            const auto t = renumber(c.target, l, k), r = renumber(c.reference, l, k);
            if (t && r) kept.push_back({*t, *r, c.factor, c.offset});
        }
        next.model["constraints"] = constraintsToJson(kept);
    } else if (cmd == "session_restore") {
        // Vuelve al modelo de la apertura con las restricciones actuales que sigan valiendo en él
        next.model = s.original;
        std::copy(s.originalBaseline, s.originalBaseline + 4, next.baseline);
        next.fitted = 0;
        Json valid = Json::array();
        if (s.model.contains("constraints"))
            for (const auto& c : s.model["constraints"].asArray()) {
                Json trial = valid;
                trial.push_back(c);
                try {
                    parseConstraints(trial, next.model);
                    valid = trial;
                } catch (const std::exception&) {
                }
            }
        next.model["constraints"] = valid;
    } else {
        throw std::runtime_error("orden desconocida: " + cmd);
    }

    Json state = sessionState(next);   // si falla, la sesión no cambia
    s = next;
    for (const auto& [k, v] : extra.asObject()) state[k] = v;
    return state;
}

} // namespace moss
