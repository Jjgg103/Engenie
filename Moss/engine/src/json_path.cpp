#include "moss/json_path.hpp"

#include "moss/hyperfine.hpp"

#include <stdexcept>

namespace moss {

namespace {

bool isIndex(const std::string& s) {
    if (s.empty() || s.size() > 9) return false;
    for (char c : s)
        if (c < '0' || c > '9') return false;
    return true;
}

/// Valor por defecto de un campo que falta en un sitio hiperfino (el mismo que aplica el motor).
bool siteDefault(const std::vector<std::string>& path, double& value) {
    if (path.size() < 3 || !isIndex(path[path.size() - 2]) || path[path.size() - 3] != "sites") return false;
    const std::string& key = path.back();
    if (key == "weight" || key == "broadening" || key == "broadening_ratio") { value = 1.0; return true; }
    if (HyperfineParameters::indexOf(key) >= 0) { value = 0.0; return true; }
    return false;
}

} // namespace

JsonPath::JsonPath(const std::string& text) : text_(text) {
    size_t i = text.empty() || text[0] != '/' ? 0 : 1;
    if (i == text.size()) throw std::runtime_error("ruta vacía");
    std::string cur;
    for (; i <= text.size(); ++i) {
        if (i == text.size() || text[i] == '/') {
            std::string tok;
            for (size_t k = 0; k < cur.size(); ++k) {
                if (cur[k] == '~' && k + 1 < cur.size() && (cur[k + 1] == '0' || cur[k + 1] == '1')) {
                    tok += cur[k + 1] == '0' ? '~' : '/';
                    ++k;
                } else {
                    tok += cur[k];
                }
            }
            tokens_.push_back(tok);
            cur.clear();
        } else {
            cur += text[i];
        }
    }
}

double JsonPath::read(const Json& root) const {
    const Json* cur = &root;
    for (size_t k = 0; k < tokens_.size(); ++k) {
        const std::string& t = tokens_[k];
        if (cur->isArray()) {
            if (!isIndex(t) || std::stoul(t) >= cur->size())
                throw std::runtime_error("la ruta " + text_ + " no existe (índice \"" + t + "\")");
            cur = &(*cur)[size_t(std::stoul(t))];
        } else if (cur->isObject()) {
            const Json* next = cur->find(t);
            if (!next) {
                double def;
                if (k + 1 == tokens_.size() && siteDefault(tokens_, def)) return def;
                throw std::runtime_error("la ruta " + text_ + " no existe (falta \"" + t + "\")");
            }
            cur = next;
        } else {
            throw std::runtime_error("la ruta " + text_ + " atraviesa un valor que no es lista ni objeto"
                                     " (para un campo del material, escríbalo como {\"base\": …})");
        }
    }
    if (!cur->isNumber()) throw std::runtime_error("la ruta " + text_ + " no es un número");
    return cur->asNumber();
}

void JsonPath::write(Json& root, double value) const {
    Json* cur = &root;
    for (size_t k = 0; k + 1 < tokens_.size(); ++k)
        cur = cur->isArray() ? &cur->at(size_t(std::stoul(tokens_[k]))) : &(*cur)[tokens_[k]];
    if (cur->isArray()) cur->at(size_t(std::stoul(tokens_.back()))) = Json(value);
    else (*cur)[tokens_.back()] = Json(value);
}

std::vector<Constraint> parseConstraints(const Json& list, const Json& root) {
    std::vector<Constraint> out;
    for (const auto& e : list.asArray()) {
        Constraint c;
        c.target = JsonPath(e["path"].asString());
        c.reference = JsonPath(e["reference"].asString());
        c.factor = e.number("factor", 1.0);
        c.offset = e.number("offset", 0.0);
        if (c.target == c.reference)
            throw std::runtime_error("restricción: " + c.target.text() + " no puede ser su propia referencia");
        for (const auto& o : out)
            if (o.target == c.target) throw std::runtime_error("restricción: " + c.target.text() + " tiene dos reglas");
        c.target.read(root);
        c.reference.read(root);
        out.push_back(c);
    }
    for (const auto& c : out)
        for (const auto& o : out)
            if (c.reference == o.target)
                throw std::runtime_error("restricción: " + o.target.text() + " está restringido y no puede servir de "
                                         "referencia a " + c.target.text() + " (sin cadenas)");
    return out;
}

void applyConstraints(const std::vector<Constraint>& constraints, Json& root) {
    for (const auto& c : constraints) c.target.write(root, c.factor * c.reference.read(root) + c.offset);
}

Json constraintsToJson(const std::vector<Constraint>& constraints) {
    Json out = Json::array();
    for (const auto& c : constraints) {
        Json e = Json::object();
        e["path"] = c.target.text();
        e["reference"] = c.reference.text();
        e["factor"] = c.factor;
        e["offset"] = c.offset;
        out.push_back(e);
    }
    return out;
}

} // namespace moss
