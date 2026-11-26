#pragma once
// Rutas JSON (RFC 6901) a los números de una petición: "/layers/0/sites/1/quadrupole".
// Las usan los parámetros libres del ajuste y las restricciones entre parámetros.
#include "moss/json.hpp"

#include <string>
#include <vector>

namespace moss {

class JsonPath {
public:
    JsonPath() = default;
    explicit JsonPath(const std::string& text);   // con o sin '/' inicial; escapes ~0 y ~1

    const std::string& text() const { return text_; }
    const std::vector<std::string>& tokens() const { return tokens_; }
    const std::string& key() const { return tokens_.back(); }
    bool operator==(const JsonPath& o) const { return tokens_ == o.tokens_; }
    bool operator!=(const JsonPath& o) const { return !(*this == o); }

    /// El número de la ruta. Un campo que falta en un sitio hiperfino vale lo que el motor le
    /// daría por defecto (weight y broadening 1, los parámetros hiperfinos 0). Error claro si no existe.
    double read(const Json& root) const;
    /// Escribe el número (crea la última clave si falta). Hay que haber comprobado la ruta con read.
    void write(Json& root, double value) const;

private:
    std::string text_;
    std::vector<std::string> tokens_;
};

/// Restricción entre parámetros: el de `target` vale factor · el de `reference` + offset.
struct Constraint {
    JsonPath target, reference;
    double factor = 1.0, offset = 0.0;
};

/// Lee "constraints": [{"path": …, "reference": …, "factor": 1, "offset": 0}, …] y comprueba que
/// cada destino tiene una sola regla, no es su propia referencia ni sirve de referencia a otra
/// regla (sin cadenas ni ciclos) y que las rutas existen en `root`.
std::vector<Constraint> parseConstraints(const Json& list, const Json& root);

/// Pone en `root` los valores de los parámetros restringidos.
void applyConstraints(const std::vector<Constraint>& constraints, Json& root);

Json constraintsToJson(const std::vector<Constraint>& constraints);

} // namespace moss
