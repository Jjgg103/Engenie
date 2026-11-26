#include "moss/json.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>

namespace moss {

Json::Json(const std::vector<double>& v) : type_(Type::Array), arr_(std::make_shared<Array>()) {
    arr_->reserve(v.size());
    for (double x : v) arr_->emplace_back(x);
}

void Json::typeError(const char* expected) const {
    static const char* names[] = {"null", "booleano", "número", "cadena", "lista", "objeto"};
    throw JsonError(std::string("JSON: se esperaba ") + expected + " y hay " + names[int(type_)]);
}

bool Json::asBool() const { if (type_ != Type::Bool) typeError("booleano"); return bool_; }
double Json::asNumber() const { if (type_ != Type::Number) typeError("número"); return num_; }
int Json::asInt() const { return int(std::lround(asNumber())); }
const std::string& Json::asString() const { if (type_ != Type::String) typeError("cadena"); return str_; }
const Json::Array& Json::asArray() const { if (type_ != Type::Array) typeError("lista"); return *arr_; }
const Json::Object& Json::asObject() const { if (type_ != Type::Object) typeError("objeto"); return *obj_; }

std::vector<double> Json::asNumbers() const {
    std::vector<double> out;
    for (const auto& v : asArray()) out.push_back(v.asNumber());
    return out;
}

bool Json::contains(const std::string& key) const {
    return type_ == Type::Object && obj_->count(key) > 0;
}

const Json& Json::operator[](const std::string& key) const {
    const auto& o = asObject();
    auto it = o.find(key);
    if (it == o.end()) throw JsonError("JSON: falta la clave \"" + key + "\"");
    return it->second;
}

Json& Json::operator[](const std::string& key) {
    if (type_ == Type::Null) { type_ = Type::Object; obj_ = std::make_shared<Object>(); }
    if (type_ != Type::Object) typeError("objeto");
    if (obj_.use_count() > 1) obj_ = std::make_shared<Object>(*obj_);   // copia al escribir
    return (*obj_)[key];
}

const Json* Json::find(const std::string& key) const {
    if (type_ != Type::Object) return nullptr;
    auto it = obj_->find(key);
    if (it == obj_->end() || it->second.isNull()) return nullptr;
    return &it->second;
}

void Json::erase(const std::string& key) {
    if (type_ != Type::Object || !obj_->count(key)) return;
    if (obj_.use_count() > 1) obj_ = std::make_shared<Object>(*obj_);   // copia al escribir
    obj_->erase(key);
}

double Json::number(const std::string& key, double fallback) const {
    const Json* v = find(key);
    return v ? v->asNumber() : fallback;
}
int Json::integer(const std::string& key, int fallback) const {
    const Json* v = find(key);
    return v ? v->asInt() : fallback;
}
bool Json::boolean(const std::string& key, bool fallback) const {
    const Json* v = find(key);
    return v ? v->asBool() : fallback;
}
std::string Json::string(const std::string& key, const std::string& fallback) const {
    const Json* v = find(key);
    return v ? v->asString() : fallback;
}

size_t Json::size() const {
    if (type_ == Type::Array) return arr_->size();
    if (type_ == Type::Object) return obj_->size();
    return 0;
}

const Json& Json::operator[](size_t i) const {
    const auto& a = asArray();
    if (i >= a.size()) throw JsonError("JSON: índice fuera de la lista");
    return a[i];
}

Json& Json::at(size_t i) {
    if (type_ != Type::Array) typeError("lista");
    if (i >= arr_->size()) throw JsonError("JSON: índice fuera de la lista");
    if (arr_.use_count() > 1) arr_ = std::make_shared<Array>(*arr_);   // copia al escribir
    return (*arr_)[i];
}

void Json::push_back(Json v) {
    if (type_ == Type::Null) { type_ = Type::Array; arr_ = std::make_shared<Array>(); }
    if (type_ != Type::Array) typeError("lista");
    if (arr_.use_count() > 1) arr_ = std::make_shared<Array>(*arr_);
    arr_->push_back(std::move(v));
}

// ---------------------------------------------------------------- lectura

namespace {

class Parser {
public:
    explicit Parser(const std::string& s) : s_(s) {}

    Json parseDocument() {
        Json v = value();
        skip();
        if (p_ != s_.size()) fail("texto sobrante");
        return v;
    }

private:
    [[noreturn]] void fail(const std::string& what) const {
        throw JsonError("JSON inválido (posición " + std::to_string(p_) + "): " + what);
    }
    void skip() {
        while (p_ < s_.size() && (s_[p_] == ' ' || s_[p_] == '\t' || s_[p_] == '\n' || s_[p_] == '\r')) ++p_;
    }
    char peek() { skip(); return p_ < s_.size() ? s_[p_] : '\0'; }
    void expect(char c) {
        if (peek() != c) fail(std::string("se esperaba '") + c + "'");
        ++p_;
    }
    bool literal(const char* w) {
        size_t n = std::char_traits<char>::length(w);
        if (s_.compare(p_, n, w) == 0) { p_ += n; return true; }
        return false;
    }

    Json value() {
        char c = peek();
        if (c == '{') return object();
        if (c == '[') return array();
        if (c == '"') return Json(string());
        if (literal("true")) return Json(true);
        if (literal("false")) return Json(false);
        if (literal("null")) return Json();
        if (literal("NaN")) return Json(std::nan(""));
        if (c == '-' || (c >= '0' && c <= '9')) return number();
        fail("valor inesperado");
    }

    Json object() {
        expect('{');
        Json::Object o;
        if (peek() == '}') { ++p_; return Json(std::move(o)); }
        while (true) {
            if (peek() != '"') fail("se esperaba una clave");
            std::string k = string();
            expect(':');
            o[k] = value();
            char c = peek();
            ++p_;
            if (c == '}') break;
            if (c != ',') fail("se esperaba ',' o '}'");
        }
        return Json(std::move(o));
    }

    Json array() {
        expect('[');
        Json::Array a;
        if (peek() == ']') { ++p_; return Json(std::move(a)); }
        while (true) {
            a.push_back(value());
            char c = peek();
            ++p_;
            if (c == ']') break;
            if (c != ',') fail("se esperaba ',' o ']'");
        }
        return Json(std::move(a));
    }

    Json number() {
        const char* begin = s_.c_str() + p_;
        char* end = nullptr;
        double v = std::strtod(begin, &end);
        if (end == begin) fail("número inválido");
        p_ += size_t(end - begin);
        return Json(v);
    }

    static void appendUtf8(std::string& out, unsigned cp) {
        if (cp < 0x80) out += char(cp);
        else if (cp < 0x800) { out += char(0xC0 | (cp >> 6)); out += char(0x80 | (cp & 0x3F)); }
        else if (cp < 0x10000) {
            out += char(0xE0 | (cp >> 12)); out += char(0x80 | ((cp >> 6) & 0x3F)); out += char(0x80 | (cp & 0x3F));
        } else {
            out += char(0xF0 | (cp >> 18)); out += char(0x80 | ((cp >> 12) & 0x3F));
            out += char(0x80 | ((cp >> 6) & 0x3F)); out += char(0x80 | (cp & 0x3F));
        }
    }

    unsigned hex4() {
        if (p_ + 4 > s_.size()) fail("escape \\u incompleto");
        unsigned v = unsigned(std::stoul(s_.substr(p_, 4), nullptr, 16));
        p_ += 4;
        return v;
    }

    std::string string() {
        expect('"');
        std::string out;
        while (p_ < s_.size()) {
            char c = s_[p_++];
            if (c == '"') return out;
            if (c != '\\') { out += c; continue; }
            if (p_ >= s_.size()) break;
            char e = s_[p_++];
            switch (e) {
                case '"': out += '"'; break;
                case '\\': out += '\\'; break;
                case '/': out += '/'; break;
                case 'b': out += '\b'; break;
                case 'f': out += '\f'; break;
                case 'n': out += '\n'; break;
                case 'r': out += '\r'; break;
                case 't': out += '\t'; break;
                case 'u': {
                    unsigned cp = hex4();
                    if (cp >= 0xD800 && cp < 0xDC00 && s_.compare(p_, 2, "\\u") == 0) {
                        p_ += 2;
                        unsigned lo = hex4();
                        cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
                    }
                    appendUtf8(out, cp);
                    break;
                }
                default: fail("escape desconocido");
            }
        }
        fail("cadena sin cerrar");
    }

    const std::string& s_;
    size_t p_ = 0;
};

void dumpString(std::string& out, const std::string& s) {
    out += '"';
    for (unsigned char c : s) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof buf, "\\u%04x", c);
                    out += buf;
                } else {
                    out += char(c);
                }
        }
    }
    out += '"';
}

void newline(std::string& out, int indent, int level) {
    if (indent < 0) return;
    out += '\n';
    out.append(size_t(indent * level), ' ');
}

} // namespace

Json Json::parse(const std::string& text) { return Parser(text).parseDocument(); }

Json Json::parseFile(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw JsonError("no se puede abrir " + path);
    std::stringstream ss;
    ss << f.rdbuf();
    try {
        return parse(ss.str());
    } catch (const JsonError& e) {
        throw JsonError(path + ": " + e.what());
    }
}

std::string Json::dump(int indent) const {
    std::string out;
    dumpTo(out, indent, 0);
    return out;
}

void Json::dumpTo(std::string& out, int indent, int level) const {
    switch (type_) {
        case Type::Null: out += "null"; break;
        case Type::Bool: out += bool_ ? "true" : "false"; break;
        case Type::Number: {
            if (!std::isfinite(num_)) { out += "null"; break; }   // JSON no admite NaN ni infinito
            char buf[32];
            std::snprintf(buf, sizeof buf, "%.17g", num_);
            // Más corto si la representación con 15 cifras es exacta
            char shortBuf[32];
            std::snprintf(shortBuf, sizeof shortBuf, "%.15g", num_);
            out += (std::strtod(shortBuf, nullptr) == num_) ? shortBuf : buf;
            break;
        }
        case Type::String: dumpString(out, str_); break;
        case Type::Array: {
            out += '[';
            bool first = true;
            for (const auto& v : *arr_) {
                if (!first) out += ',';
                first = false;
                if (indent >= 0 && (v.isArray() || v.isObject())) newline(out, indent, level + 1);
                v.dumpTo(out, indent, level + 1);
            }
            out += ']';
            break;
        }
        case Type::Object: {
            out += '{';
            bool first = true;
            for (const auto& [k, v] : *obj_) {
                if (!first) out += ',';
                first = false;
                newline(out, indent, level + 1);
                dumpString(out, k);
                out += indent >= 0 ? ": " : ":";
                v.dumpTo(out, indent, level + 1);
            }
            if (!obj_->empty()) newline(out, indent, level);
            out += '}';
            break;
        }
    }
}

} // namespace moss
