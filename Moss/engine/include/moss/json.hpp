#pragma once
// Valor JSON mínimo (sin dependencias): null, booleano, número, cadena, lista y objeto.
// Lo usan los datos (data/*.json) y el protocolo de moss_cli (una petición JSON por línea).
#include <cstdint>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace moss {

class JsonError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

class Json {
public:
    enum class Type { Null, Bool, Number, String, Array, Object };
    using Array = std::vector<Json>;
    using Object = std::map<std::string, Json>;

    Json() = default;
    Json(std::nullptr_t) {}
    Json(bool b) : type_(Type::Bool), bool_(b) {}
    Json(int v) : type_(Type::Number), num_(v) {}
    Json(long v) : type_(Type::Number), num_(double(v)) {}
    Json(long long v) : type_(Type::Number), num_(double(v)) {}
    Json(size_t v) : type_(Type::Number), num_(double(v)) {}
    Json(double v) : type_(Type::Number), num_(v) {}
    Json(const char* s) : type_(Type::String), str_(s) {}
    Json(std::string s) : type_(Type::String), str_(std::move(s)) {}
    Json(Array a) : type_(Type::Array), arr_(std::make_shared<Array>(std::move(a))) {}
    Json(Object o) : type_(Type::Object), obj_(std::make_shared<Object>(std::move(o))) {}
    Json(const std::vector<double>& v);

    static Json array() { return Json(Array{}); }
    static Json object() { return Json(Object{}); }

    Type type() const { return type_; }
    bool isNull() const { return type_ == Type::Null; }
    bool isBool() const { return type_ == Type::Bool; }
    bool isNumber() const { return type_ == Type::Number; }
    bool isString() const { return type_ == Type::String; }
    bool isArray() const { return type_ == Type::Array; }
    bool isObject() const { return type_ == Type::Object; }

    bool asBool() const;
    double asNumber() const;
    int asInt() const;
    const std::string& asString() const;
    const Array& asArray() const;
    const Object& asObject() const;
    std::vector<double> asNumbers() const;

    // Objeto
    bool contains(const std::string& key) const;
    const Json& operator[](const std::string& key) const;   // error si falta
    Json& operator[](const std::string& key);              // crea la clave (y el objeto si es null)
    const Json* find(const std::string& key) const;         // nullptr si falta o es null
    void erase(const std::string& key);                     // quita la clave (si es un objeto)
    double number(const std::string& key, double fallback) const;
    int integer(const std::string& key, int fallback) const;
    bool boolean(const std::string& key, bool fallback) const;
    std::string string(const std::string& key, const std::string& fallback) const;

    // Lista
    size_t size() const;
    const Json& operator[](size_t i) const;
    Json& at(size_t i);                                    // modificable (copia al escribir)
    void push_back(Json v);

    static Json parse(const std::string& text);
    static Json parseFile(const std::string& path);
    std::string dump(int indent = -1) const;

private:
    void dumpTo(std::string& out, int indent, int level) const;
    [[noreturn]] void typeError(const char* expected) const;

    Type type_ = Type::Null;
    bool bool_ = false;
    double num_ = 0.0;
    std::string str_;
    std::shared_ptr<Array> arr_;
    std::shared_ptr<Object> obj_;
};

} // namespace moss
