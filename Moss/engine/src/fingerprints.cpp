// Huellas de los materiales y verificación (port de la parte 3 de analisis.py).
#include "moss/fingerprints.hpp"

#include "moss/analysis_math.hpp"
#include "moss/fit.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace moss::analysis {

namespace {

constexpr double kSigmaIS = 0.04, kSigmaQS = 0.06, kSigmaField = 0.6;   // dispersión propia de una huella
constexpr double kSigmaArea = 0.10;
constexpr double kMinProbability = 0.05;
constexpr double kMinArea = 0.03;
constexpr double kReferenceLimit = 0.5;
constexpr double kChi2Undetermined = 4.0;
constexpr size_t kMaxHypotheses = 5;

std::string trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    const size_t b = s.find_last_not_of(" \t\r\n");
    return s.substr(a, b - a + 1);
}

std::vector<std::string> split(const std::string& s, char sep) {
    std::vector<std::string> out;
    std::string cur;
    for (char c : s) {
        if (c == sep) { out.push_back(cur); cur.clear(); }
        else cur += c;
    }
    out.push_back(cur);
    return out;
}

std::vector<std::string> words(const std::string& s) {
    std::istringstream ss(s);
    std::vector<std::string> out;
    for (std::string w; ss >> w;) out.push_back(w);
    return out;
}

/// '0.37(2)' → (0.37, 0.02); '33.0' → (33.0, nada)
std::pair<double, std::optional<double>> valueWithError(const std::string& text) {
    static const std::regex re(R"(([-+]?\d*\.?\d+)(?:\((\d+)\))?)");
    std::smatch m;
    const std::string t = trim(text);
    if (!std::regex_match(t, m, re)) throw std::runtime_error("huella: valor no válido «" + text + "»");
    const double v = std::stod(m[1].str());
    if (!m[2].matched) return {v, std::nullopt};
    const std::string num = m[1].str();
    const size_t dot = num.find('.');
    const int decimals = dot == std::string::npos ? 0 : int(num.size() - dot - 1);
    return {v, std::stod(m[2].str()) * std::pow(10.0, -decimals)};
}

double sigmaSinglet(const Pattern& iso) { return iso.naturalWidth; }

struct Row {
    double o, so, r, sh, fd, fe;   // medido, σ medida, huella, σ huella, lleva δ, escala con k
};

std::optional<std::vector<Row>> rows(const Pattern& iso, Type type, const Component& c, const Component& s,
                                     const FingerprintSite& site) {
    const Type t = baseType(type);
    if ((t == Type::Sextet) != (site.type == Type::Sextet)) return std::nullopt;
    auto sh = [&](Param p, double fallback) {
        const auto& v = site.s[p];
        return v && *v != 0.0 ? *v : fallback;
    };
    std::vector<Row> f = {{c[IS], s[IS], site.p[IS], sh(IS, kSigmaIS), 1.0, 1.0}};
    if (t == Type::Sextet) {
        f.push_back({c[QS], s[QS], site.p[QS], sh(QS, kSigmaQS), 0.0, 1.0});
        f.push_back({c[Field], s[Field], site.p[Field], sh(Field, kSigmaField), 0.0, 1.0});
    } else if (!(t == Type::Singlet && site.type == Type::Singlet)) {
        // Un singlete y un doblete poco desdoblado se confunden: se comparan como dobletes
        const double qs = t == Type::Doublet ? std::fabs(c[QS]) : 0.0;
        const double sqs = t == Type::Doublet ? s[QS] : sigmaSinglet(iso);
        const double sref = std::hypot(sh(QS, kSigmaQS), site.type == Type::Singlet ? sigmaSinglet(iso) : 0.0);
        f.push_back({qs, sqs, std::fabs(site.type == Type::Singlet ? 0.0 : site.p[QS]), sref, 0.0, 1.0});
    }
    return f;
}

std::vector<Row> areaRows(const std::vector<std::pair<int, int>>& mapping, const std::vector<FingerprintSite>& sites,
                          const std::vector<double>& fractions, const std::vector<double>& sigmaFractions) {
    if (mapping.size() < 2) return {};
    for (const auto& [i, k] : mapping)
        if (!sites[size_t(k)].weight) return {};
    double total = 0.0, weights = 0.0;
    for (const auto& [i, k] : mapping) {
        total += fractions[size_t(i)];
        weights += *sites[size_t(k)].weight;
    }
    if (total <= 0) return {};
    std::vector<Row> out;
    for (size_t q = 0; q + 1 < mapping.size(); ++q) {
        const auto [i, k] = mapping[q];
        out.push_back({fractions[size_t(i)] / total, sigmaFractions[size_t(i)] / total, *sites[size_t(k)].weight / weights,
                       kSigmaArea, 0.0, 0.0});
    }
    return out;
}

struct ScaleFit {
    double k, sk, d, sd, chi2;
    size_t rows;
    std::vector<double> chi2Rows;
};

/// k y δ que mejor llevan lo medido a las huellas: k·medido + δ ≈ huella (lineal en k y δ; los
/// pesos dependen de k y se itera), dentro de sus intervalos
ScaleFit fitScale(const std::vector<Row>& f, const Options& opc) {
    const bool kFree = opc.scaleFree(), dFree = !opc.isReference;
    double k = std::clamp(1.0, opc.scale.first, opc.scale.second);
    double d = dFree ? 0.0 : *opc.isReference;
    double sk = 0.0, sd = 0.0;
    auto factor = [](double k, double fe) { return fe * k + (1 - fe); };

    auto solve = [&](double k, double d, bool kl, bool dl, double& kOut, double& dOut, double& skOut, double& sdOut) {
        kOut = k;
        dOut = d;
        skOut = sdOut = 0.0;
        std::vector<std::vector<double>> cols;
        std::vector<double> w(f.size()), y(f.size());
        for (size_t i = 0; i < f.size(); ++i) {
            const Row& r = f[i];
            w[i] = 1 / (std::pow(factor(k, r.fe), 2) * r.so * r.so + r.sh * r.sh);
            y[i] = r.r - (1 - r.fe) * r.o - (kl ? 0 : k * r.fe * r.o) - (dl ? 0 : d * r.fd);
        }
        if (kl) { std::vector<double> c; for (const Row& r : f) c.push_back(r.fe * r.o); cols.push_back(c); }
        if (dl) { std::vector<double> c; for (const Row& r : f) c.push_back(r.fd); cols.push_back(c); }
        if (cols.empty()) return;
        const size_t m = cols.size();
        std::vector<std::vector<double>> M(m, std::vector<double>(m, 0.0));
        std::vector<double> b(m, 0.0);
        for (size_t a = 0; a < m; ++a) {
            for (size_t i = 0; i < f.size(); ++i) b[a] += cols[a][i] * w[i] * y[i];
            for (size_t c = 0; c < m; ++c)
                for (size_t i = 0; i < f.size(); ++i) M[a][c] += cols[a][i] * w[i] * cols[c][i];
        }
        const auto cov = pseudoInverseSymmetric(M);   // mínimos cuadrados de norma mínima
        std::vector<double> sol(m, 0.0);
        for (size_t a = 0; a < m; ++a)
            for (size_t c = 0; c < m; ++c) sol[a] += cov[a][c] * b[c];
        size_t j = 0;
        if (kl) { kOut = sol[0]; skOut = std::sqrt(std::max(cov[0][0], 0.0)); j = 1; }
        if (dl) { dOut = sol[j]; sdOut = std::sqrt(std::max(cov[j][j], 0.0)); }
    };

    for (int it = 0; it < 4; ++it) {
        solve(k, d, kFree, dFree, k, d, sk, sd);
        if (kFree && !(opc.scale.first <= k && k <= opc.scale.second)) {
            k = std::clamp(k, opc.scale.first, opc.scale.second);
            double k2, sk2;
            solve(k, d, false, dFree, k2, d, sk2, sd);
        }
        if (dFree) d = std::clamp(d, -kReferenceLimit, kReferenceLimit);
    }
    ScaleFit out{k, sk, d, sd, 0.0, f.size(), {}};
    for (const Row& r : f) {
        const double fk = factor(k, r.fe);
        const double c = std::pow(fk * r.o + d * r.fd - r.r, 2) / (fk * fk * r.so * r.so + r.sh * r.sh);
        out.chi2Rows.push_back(c);
        out.chi2 += c;
    }
    return out;
}

std::vector<double> freeTemperatures() {
    std::vector<double> t(48);
    for (int i = 0; i < 48; ++i) t[size_t(i)] = std::exp(std::log(4.0) + (std::log(1000.0) - std::log(4.0)) * i / 47.0);
    return t;
}

double round3(double x) { return std::nearbyint(x * 1000.0) / 1000.0; }

} // namespace

std::optional<std::vector<FingerprintSite>> Fingerprint::sitesAt(double temperature, double mass) const {
    if (!(validity.first <= temperature && temperature <= validity.second)) return std::nullopt;
    const double t = round3(temperature);
    const double dis = amath::secondOrderDoppler(t, debye, mass) - amath::secondOrderDoppler(tRef, debye, mass);
    double factor = 1.0;
    const bool magnetic = std::any_of(sites.begin(), sites.end(), [](const FingerprintSite& s) { return s.type == Type::Sextet; });
    if (order && magnetic) {
        const auto [spin, tOrder] = *order;
        auto mag = [&](double T) {
            return kuzmin ? amath::kuzminMagnetization(T, tOrder, kuzmin->first, kuzmin->second)
                          : amath::reducedMagnetization(T, tOrder, spin);
        };
        const double ref = mag(tRef), now = mag(t);
        if (now <= 0 || ref <= 0) return std::nullopt;
        factor = now / ref;
    }
    std::vector<FingerprintSite> out = sites;
    for (auto& s : out) {
        s.p[IS] += dis;
        if (s.type == Type::Sextet) s.p[Field] *= factor;
    }
    return out;
}

MaterialPhysics MaterialPhysics::load(const std::string& path) {
    MaterialPhysics m;
    const Json doc = Json::parseFile(path);
    for (const auto& [k, v] : doc["debye"].asObject()) m.debye[k] = v.asNumber();
    for (const auto& [k, v] : doc["magnetism"].asObject()) {
        m.magnetism[k] = {v["spin"].asNumber(), v["order"].asNumber()};
        m.magnets[k] = {v["spin"].asNumber(), v["order"].asNumber(), v.number("field_0K", 0.0),
                        v.string("type", "F") == "AF"};
    }
    return m;
}

std::vector<Fingerprint> parseFingerprints(const std::string& text, const MaterialPhysics& physics) {
    std::vector<Fingerprint> out;
    std::istringstream in(text);
    for (std::string raw; std::getline(in, raw);) {
        const std::string line = trim(raw.substr(0, raw.find('#')));
        const size_t eq = line.find('=');
        if (line.empty() || eq == std::string::npos) continue;
        Fingerprint fp;
        fp.name = trim(line.substr(0, eq));
        std::vector<std::string> fields = split(line.substr(eq + 1), ';');
        for (auto& f : fields) f = trim(f);
        if (fields.size() < 3) continue;
        fp.material = fields[0];
        fp.isotope = fields[1];
        for (const std::string& siteText : split(fields[2], '|')) {
            std::vector<std::string> parts = words(siteText);
            if (parts.empty()) throw std::runtime_error("huella " + fp.name + ": sitio vacío");
            FingerprintSite s;
            if (parts.back()[0] == '@') {
                s.weight = std::stod(parts.back().substr(1));
                parts.pop_back();
            }
            std::vector<Param> names;
            if (parts[0] == "singlete") { s.type = Type::Singlet; names = {IS}; }
            else if (parts[0] == "doblete") { s.type = Type::Doublet; names = {IS, QS}; }
            else if (parts[0] == "sextete") { s.type = Type::Sextet; names = {IS, QS, Field}; }
            else throw std::runtime_error("huella " + fp.name + ": tipo de sitio desconocido «" + parts[0] + "»");
            for (size_t q = 0; q < names.size() && q + 1 < parts.size(); ++q) {
                const auto [v, e] = valueWithError(parts[q + 1]);
                s.p[names[q]] = v;
                s.s[names[q]] = e;
            }
            fp.sites.push_back(s);
        }
        if (fields.size() > 3 && !fields[3].empty()) {
            fp.formula = fields[3];
            fp.elements = elementsOf(fields[3]);
        }
        std::map<std::string, std::string> opts;
        if (fields.size() > 4)
            for (const std::string& o : words(fields[4])) {
                const size_t e = o.find('=');
                if (e != std::string::npos) opts[o.substr(0, e)] = o.substr(e + 1);
            }
        if (opts.count("validez")) {
            const auto ab = split(opts["validez"], '-');
            fp.validity = {std::stod(ab.at(0)), std::stod(ab.at(1))};
        }
        if (opts.count("orden")) {
            fp.order = {amath::parseSpin(opts.count("spin") ? opts["spin"] : "1"), std::stod(opts["orden"])};
        } else {
            auto it = physics.magnetism.find(fp.material);
            if (it != physics.magnetism.end() && it->second.first > 0) fp.order = it->second;
        }
        if (opts.count("kuzmin")) {
            const auto sp = split(opts["kuzmin"], ',');
            fp.kuzmin = {std::stod(sp.at(0)), std::stod(sp.at(1))};
        }
        fp.tRef = opts.count("T") ? std::stod(opts["T"]) : 295.0;
        if (opts.count("debye")) fp.debye = std::stod(opts["debye"]);
        else if (physics.debye.count(fp.material)) fp.debye = physics.debye.at(fp.material);
        if (opts.count("densidad")) fp.density = std::stod(opts["densidad"]);
        out.push_back(fp);
    }
    return out;
}

std::optional<double> fingerprintChi2(const Pattern& iso, Type t, const Component& c, const Component& s,
                                      const FingerprintSite& site) {
    const auto f = rows(iso, t, c, s, site);
    if (!f) return std::nullopt;
    double total = 0.0;
    for (const Row& r : *f) total += (r.o - r.r) * (r.o - r.r) / (r.so * r.so + r.sh * r.sh);
    return total;
}

namespace {

std::pair<std::string, std::string> verdictOf(const Hypothesis& h, int important, const Options& opc) {
    if (h.dof <= 0) return {"indeterminado", "indeterminada"};
    const std::string v = h.explained == important ? "si" : "parcial";
    if (opc.freeExperimental() == 0) return {v, "alta"};
    return {v, h.dof >= 2 ? "media" : "baja"};
}

} // namespace

void verify(Model& m, const std::vector<Fingerprint>& library, const Pattern& iso, const Options& opc) {
    std::vector<const Fingerprint*> materials;
    for (const auto& f : library)
        if (f.isotope == iso.name) materials.push_back(&f);
    m.discarded = 0;
    if (opc.elements) {
        std::vector<const Fingerprint*> ok;
        for (const auto* f : materials)
            if (!f->elements || std::includes(opc.elements->begin(), opc.elements->end(), f->elements->begin(), f->elements->end()))
                ok.push_back(f);
        m.discarded = int(materials.size() - ok.size());
        materials = ok;
    }
    m.materialsUsed = int(materials.size());

    const size_t n = m.types.size();
    const auto comps = m.components();
    const auto sig = m.errors();
    std::set<int> important;
    for (size_t i = 0; i < n; ++i)
        if (m.fractions[i] >= kMinArea) important.insert(int(i));
    const int fewer = opc.freeExperimental();

    using Mapping = std::vector<std::pair<int, int>>;   // (componente, sitio)
    using Chosen = std::vector<std::pair<const Fingerprint*, Mapping>>;

    auto mappings = [&](const Fingerprint& f, const std::set<int>& used) {
        std::vector<Mapping> out;
        Mapping cur;
        std::function<void(size_t)> rec = [&](size_t k) {
            if (k == f.sites.size()) { out.push_back(cur); return; }
            for (size_t i = 0; i < n; ++i) {
                if (used.count(int(i))) continue;
                if (std::any_of(cur.begin(), cur.end(), [&](const auto& a) { return a.first == int(i); })) continue;
                if (rows(iso, m.types[i], comps[i], sig[i], f.sites[k])) {
                    cur.push_back({int(i), int(k)});
                    rec(k + 1);
                    cur.pop_back();
                }
            }
        };
        rec(0);
        return out;
    };

    struct Eval {
        double temperature;
        ScaleFit fit;
        std::vector<int> origin;
    };
    auto evaluateAt = [&](const Chosen& chosen, double temperature) -> std::optional<Eval> {
        std::vector<Row> all;
        std::vector<int> origin;
        for (const auto& [f, mapping] : chosen) {
            const auto sites = f->sitesAt(temperature, iso.mass);
            if (!sites) return std::nullopt;
            for (const auto& [i, k] : mapping) {
                const auto r = rows(iso, m.types[size_t(i)], comps[size_t(i)], sig[size_t(i)], (*sites)[size_t(k)]);
                all.insert(all.end(), r->begin(), r->end());
                origin.insert(origin.end(), r->size(), i);
            }
            const auto ar = areaRows(mapping, *sites, m.fractions, m.sigmaFractions);
            all.insert(all.end(), ar.begin(), ar.end());
            origin.insert(origin.end(), ar.size(), -1);
        }
        return Eval{temperature, fitScale(all, opc), origin};
    };

    const std::vector<double> grid = freeTemperatures();
    auto evaluate = [&](const Chosen& chosen) -> std::optional<Hypothesis> {
        std::optional<Eval> r;
        if (opc.temperature) {
            r = evaluateAt(chosen, *opc.temperature);
        } else {
            size_t bestJ = 0;
            for (size_t j = 0; j < grid.size(); ++j) {
                auto e = evaluateAt(chosen, grid[j]);
                if (e && (!r || e->fit.chi2 < r->fit.chi2)) { r = e; bestJ = j; }
            }
            if (!r) return std::nullopt;
            const double lo = grid[bestJ == 0 ? 0 : bestJ - 1], hi = grid[std::min(bestJ + 1, grid.size() - 1)];
            if (hi > lo) {
                const double lt = amath::minimizeBounded(
                    [&](double x) {
                        const auto e = evaluateAt(chosen, std::exp(x));
                        return e ? e->fit.chi2 : std::numeric_limits<double>::infinity();
                    },
                    std::log(lo), std::log(hi), 1e-3);
                const auto rf = evaluateAt(chosen, std::exp(lt));
                if (rf && rf->fit.chi2 < r->fit.chi2) r = rf;
            }
        }
        if (!r) return std::nullopt;
        Hypothesis h;
        for (const auto& [f, mapping] : chosen) {
            h.materials.push_back(f->name);
            for (const auto& [i, k] : mapping) {
                double c2 = 0.0;
                int cnt = 0;
                for (size_t q = 0; q < r->origin.size(); ++q)
                    if (r->origin[q] == i) { c2 += r->fit.chi2Rows[q]; ++cnt; }
                h.assignment[i] = {f->name, f->material, k + 1, amath::chi2Survival(c2, cnt)};
            }
        }
        h.scale = r->fit.k;
        h.sigmaScale = r->fit.sk;
        h.reference = r->fit.d;
        h.sigmaReference = r->fit.sd;
        h.temperature = r->temperature;
        h.chi2 = r->fit.chi2;
        h.dof = int(r->fit.rows) - fewer;
        if (h.dof > 0) h.probability = amath::chi2Survival(h.chi2, h.dof);
        h.valid = h.dof > 0 ? *h.probability >= kMinProbability : h.chi2 < kChi2Undetermined;
        for (const auto& [i, a] : h.assignment) h.explained += important.count(i) ? 1 : 0;
        return h;
    };

    std::vector<Hypothesis> results;
    std::function<void(size_t, const std::set<int>&, Chosen&)> recMaterials = [&](size_t j, const std::set<int>& used,
                                                                                    Chosen& chosen) {
        if (j == materials.size()) {
            if (!chosen.empty())
                if (auto h = evaluate(chosen)) results.push_back(*h);
            return;
        }
        recMaterials(j + 1, used, chosen);
        for (const Mapping& mp : mappings(*materials[j], used)) {
            std::set<int> u = used;
            for (const auto& [i, k] : mp) u.insert(i);
            chosen.push_back({materials[j], mp});
            recMaterials(j + 1, u, chosen);
            chosen.pop_back();
        }
    };
    Chosen chosen;
    recMaterials(0, {}, chosen);

    std::vector<Hypothesis> valid;
    for (const auto& h : results)
        if (h.valid) valid.push_back(h);
    auto key = [](const Hypothesis& h) {
        return std::make_tuple(h.dof > 0, h.explained, h.probability.value_or(0.0), -int(h.materials.size()));
    };
    std::stable_sort(valid.begin(), valid.end(), [&](const Hypothesis& a, const Hypothesis& b) { return key(a) > key(b); });
    for (auto& h : valid) std::tie(h.verdict, h.confidence) = verdictOf(h, int(important.size()), opc);
    if (valid.size() > kMaxHypotheses) valid.resize(kMaxHypotheses);
    m.hypotheses = valid;
    if (!valid.empty()) {
        m.verdict = valid[0].verdict;
        m.confidence = valid[0].confidence;
    } else {
        m.verdict = "no";
        m.confidence = "";
    }
}

} // namespace moss::analysis
