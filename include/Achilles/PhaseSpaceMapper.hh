// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef PHASESPACE_MAPPER_HH
#define PHASESPACE_MAPPER_HH

#include "Achilles/Event.hh"
#include "Achilles/Mapper.hh"

namespace achilles {

class FourVector;

class PSBuilder;

class PSMapper : public Mapper<Event> {
  public:
    friend class PSBuilder;

    void GeneratePoint(Event &, const std::vector<double> &) override;
    double GenerateWeight(const Event &, std::vector<double> &) override;
    size_t NDims() const override { return lbeam->NDims() + hbeam->NDims() + finalstate->NDims(); }
    void SetLeptonBeam(Mapper_sptr<Event> _lbeam) { lbeam = _lbeam; }
    void SetHadronBeam(Mapper_sptr<Event> _hbeam) { hbeam = _hbeam; }
    void SetFinalState(Mapper_ptr<Event> _finalstate) { finalstate = std::move(_finalstate); }

    PSMapper() = default;

  private:
    Mapper_sptr<Event> lbeam{}, hbeam{};
    Mapper_ptr<Event> finalstate{};
};

} // namespace achilles

#endif