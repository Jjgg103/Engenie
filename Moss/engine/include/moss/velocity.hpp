#pragma once
// Barrido de velocidad del transductor: velocidad de cada canal del multicanal y plegado.
//
// Formas de onda (como en Interactive_Moss):
//  - linear:     una velocidad por canal, de min a max.
//  - triangular: aceleración constante; sube de min a max en medio periodo y vuelve.
//  - sinusoidal: v = −cos(2πt); los canales se juntan cerca de los extremos.
//  - square:     velocidad constante por pasos; el canal i mide una sola velocidad.
// En triangular y sinusoidal la fuente se mueve durante un canal: cada canal promedia `subsamples`
// velocidades, y el espectro plegado suma (promedia) el canal i con el N − 1 − i.
#include "moss/json.hpp"

#include <string>
#include <vector>

namespace moss {

class VelocityScan {
public:
    enum class Waveform { Linear, Triangular, Sinusoidal, Square, List };

    /// [v1, v2, ...] o {"min": -10, "max": 10, "channels": 512, "waveform": "linear", "subsamples": 16}
    static VelocityScan fromJson(const Json& j);

    Waveform waveform() const { return waveform_; }
    int channels() const { return channels_; }
    bool folds() const { return waveform_ == Waveform::Triangular || waveform_ == Waveform::Sinusoidal; }
    bool averagesChannels() const { return folds(); }

    /// Velocidades que hay que calcular (canales × submuestras, por filas).
    const std::vector<double>& samples() const { return samples_; }
    int subsamples() const { return sub_; }

    /// Intensidad y velocidad de cada canal a partir de las de las submuestras.
    void perChannel(const std::vector<double>& sampleIntensity, std::vector<double>& v, std::vector<double>& I) const;
    /// Espectro plegado (o el de los canales si la onda no se pliega).
    void folded(const std::vector<double>& channelV, const std::vector<double>& channelI,
                std::vector<double>& v, std::vector<double>& I) const;

private:
    Waveform waveform_ = Waveform::Linear;
    int channels_ = 0, sub_ = 1;
    std::vector<double> samples_;
};

} // namespace moss
