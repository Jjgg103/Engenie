#include "moss/velocity.hpp"

#include "moss/constants.hpp"

#include <cmath>
#include <stdexcept>

namespace moss {

VelocityScan VelocityScan::fromJson(const Json& j) {
    VelocityScan s;
    if (j.isArray()) {
        s.waveform_ = Waveform::List;
        s.samples_ = j.asNumbers();
        s.channels_ = int(s.samples_.size());
        if (s.samples_.empty()) throw std::runtime_error("velocity: lista vacía");
        return s;
    }
    const double vmin = j["min"].asNumber(), vmax = j["max"].asNumber();
    s.channels_ = j["channels"].asInt();
    if (s.channels_ < 2) throw std::runtime_error("velocity: channels debe ser ≥ 2");
    if (!(vmax > vmin)) throw std::runtime_error("velocity: max debe ser mayor que min");
    const std::string w = j.string("waveform", "linear");
    if (w == "linear") s.waveform_ = Waveform::Linear;
    else if (w == "triangular") s.waveform_ = Waveform::Triangular;
    else if (w == "sinusoidal") s.waveform_ = Waveform::Sinusoidal;
    else if (w == "square") s.waveform_ = Waveform::Square;
    else throw std::runtime_error("velocity: forma de onda desconocida \"" + w + "\"");

    const int n = s.channels_;
    const double center = 0.5 * (vmin + vmax), amplitude = 0.5 * (vmax - vmin);
    switch (s.waveform_) {
        case Waveform::Linear:
            for (int i = 0; i < n; ++i) s.samples_.push_back(vmin + (vmax - vmin) * i / (n - 1));
            break;
        case Waveform::Square:
            // Velocidad constante en cada medida: centro del paso i
            for (int i = 0; i < n; ++i) s.samples_.push_back(center + amplitude * (-1.0 + (2.0 * i + 1) / n));
            break;
        default: {
            s.sub_ = j.integer("subsamples", 16);
            if (s.sub_ < 1) throw std::runtime_error("velocity: subsamples debe ser ≥ 1");
            for (int i = 0; i < n; ++i)
                for (int k = 0; k < s.sub_; ++k) {
                    const double t = (i + (k + 0.5) / s.sub_) / n;   // fracción del periodo
                    const double shape = s.waveform_ == Waveform::Triangular
                                             ? (t < 0.5 ? 4 * t - 1 : 3 - 4 * t)
                                             : -std::cos(2 * constants::kPi * t);
                    s.samples_.push_back(center + amplitude * shape);
                }
        }
    }
    return s;
}

void VelocityScan::perChannel(const std::vector<double>& sampleI, std::vector<double>& v, std::vector<double>& I) const {
    v.assign(size_t(channels_), 0.0);
    I.assign(size_t(channels_), 0.0);
    for (int i = 0; i < channels_; ++i) {
        for (int k = 0; k < sub_; ++k) {
            v[size_t(i)] += samples_[size_t(i * sub_ + k)];
            I[size_t(i)] += sampleI[size_t(i * sub_ + k)];
        }
        v[size_t(i)] /= sub_;
        I[size_t(i)] /= sub_;
    }
}

void VelocityScan::folded(const std::vector<double>& cv, const std::vector<double>& ci,
                          std::vector<double>& v, std::vector<double>& I) const {
    if (!folds()) { v = cv; I = ci; return; }
    const size_t half = size_t(channels_ / 2), n = size_t(channels_);
    v.resize(half);
    I.resize(half);
    for (size_t i = 0; i < half; ++i) {
        v[i] = 0.5 * (cv[i] + cv[n - 1 - i]);
        I[i] = 0.5 * (ci[i] + ci[n - 1 - i]);
    }
}

} // namespace moss
