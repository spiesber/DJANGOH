// HepMC3 output for DJANGOH.
//
// Optional: compiled and linked only when HepMC3 is available. Without it,
// djangoh_hepmc3_dummy.f takes the place of this file.
//
// Called from HSUSER (djangoh_u.f) as CALL DJHEPM(ICALL,X,Y,Q2), with ICALL as in HSUSER.
// Switched on by the code word HEPMC3 of the input file, followed by two integers:
//   IHEPMC  0: no output (default)
//           1: text,      <OUTFILENAM>.hepmc3
//           2: ROOT tree, <OUTFILENAM>.hepmc3.tree.root (HepMC3 with its ROOT library)
//   IHEPDR  0: frame of DJANGOH, lepton beam along +z
//           1: rotated by 180 degrees about the y axis, nucleon beam along +z
//
// The event is built from the LUJETS record: beams -> boson, scattered lepton and radiated
// photon -> partons -> strings -> hadrons -> decays, with decay positions (mm) and times (mm/c).
// Status codes: 1 final, 2 decayed, 4 beam, 11-21 partons, strings and documentation lines as
// in JETSET. Events without a hadronic final state are counted and not written.

#include <cfenv>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "HepMC3/Attribute.h"
#include "HepMC3/GenCrossSection.h"
#include "HepMC3/GenEvent.h"
#include "HepMC3/GenParticle.h"
#include "HepMC3/GenRunInfo.h"
#include "HepMC3/GenVertex.h"
#include "HepMC3/WriterAscii.h"
#include "HepMC3/WriterPlugin.h"

using namespace HepMC3;

// Common blocks, declared as in the Fortran sources. Array indices are reversed.
extern "C" {
extern struct { int n, k[5][4000]; float p[5][4000], v[5][4000]; } lujets_;
extern struct { float cut[14]; int lst[40]; float parl[30], x, y, w2, q2, u; } leptou_;
extern struct { int nevhep, nhep, isthep[2000], idhep[2000], jmohep[2000][2], jdahep[2000][2];
                double phep[2000][5], vhkk[2000][4]; } hepevt_;
extern struct { double sigtot, sigtrr, sigg[20], siggrr[20]; int nevent, neve[20]; } hsnume_;
extern struct { double sp, eele, pele, epro, ppro; } hselab_;
extern struct { double mei, mef, mqi, mqf, mei2, mef2, mqi2, mqf2, mpro, mpro2; } hsgsw1_;
extern struct { double s, t, u, ss, ts, us, dkp, dkps, dkq, dkqs; } hsikp_;
extern struct { int ichnn; } hschnn_;
extern struct { int ihsonl; } hsonly_;
extern struct { int nrejcw; } hspass_;
extern struct { int ntot, npass, nqelas, nfaill, nfailq; } djpass_;
extern struct { int nsoph, nspout, nfailp, nspacc; } sppass_;
extern struct { char name[80]; int ich; } hsoutf_;
extern struct { int ihepmc, ihepdr; char version[8]; } hshepm_;       // input
extern struct { double sighep; int nhepwr, nhepsk; } hshepr_;         // result, printed by HSUSER
void djhepm_(const int* icall, const double* x, const double* y, const double* q2);
}

namespace {

std::shared_ptr<Writer> writer;
std::shared_ptr<GenRunInfo> run;

// The Fortran code may be compiled with floating point traps, which are not meant for libraries.
struct NoTraps {
  std::fenv_t env;
  NoTraps() { std::feholdexcept(&env); }
  ~NoTraps() { std::fesetenv(&env); }
};

// Record line i, counted from 1 as in Fortran.
int K(int i, int j) { return lujets_.k[j - 1][i - 1]; }
double P(int i, int j) { return lujets_.p[j - 1][i - 1]; }
double V(int i, int j) { return lujets_.v[j - 1][i - 1]; }

bool is_string(int id) { return id >= 91 && id <= 93; }
bool is_parton(int id) {
  id = std::abs(id);
  return id <= 8 || id == 21 || (id > 80 && id <= 100) || (id > 1000 && id < 10000 && id / 10 % 10 == 0);
}
bool is_elastic(int channel) { return channel == 3 || (channel >= 15 && channel <= 17); }
// The channels that DJGEVT and DJGSPH hadronize. It passes over radiation from quarks.
bool is_inelastic(int c) { return c == 1 || c == 2 || c == 6 || c == 7 || c == 8 || c == 12; }
bool is_radiative(int channel) { return channel > 3; }
bool is_final_state_radiation(int channel) { return channel == 7 || channel == 16; }

int pdg_id(int kf) {
  switch (kf) {                      // radial excitations that JETSET 7.4 numbers differently
    case 30443: return 100443;       // psi(2S)
    case 30553: return 100553;       // Upsilon(2S)
    default: return kf;
  }
}

int status(int i) {
  const int ks = K(i, 1);
  if (ks <= 10) return 1;
  if (ks == 21 || is_parton(K(i, 2))) return ks;
  return 2;
}

// True if the record holds a complete event.
bool complete(int channel) {
  const int n = lujets_.n;
  if (n < 5 || n > 4000) return false;
  if (!is_elastic(channel) && (!is_inelastic(channel) || leptou_.lst[21 - 1] != 0)) return false;
  for (int i = 1; i <= n; ++i) {
    for (int j = 1; j <= 5; ++j)
      if (!std::isfinite(P(i, j)) || !std::isfinite(V(i, j))) return false;
    if (K(i, 1) >= 1 && K(i, 1) <= 10 && is_parton(K(i, 2))) return false;
  }
  return true;
}

class EventBuilder {
 public:
  EventBuilder(GenEvent& event, int channel)
      : m_event(event), m_channel(channel), m_sign(hshepm_.ihepdr == 1 ? -1. : 1.),
        m_particle(lujets_.n + 1), m_end(lujets_.n + 1) {}

  void build() {
    const int n = lujets_.n;
    for (int i = 1; i <= n; ++i) m_particle[i] = particle(i);
    m_particle[1] = beam(1, hselab_.pele, hselab_.eele);
    m_particle[2] = beam(2, -hselab_.ppro, hselab_.epro);
    m_event.add_particle(m_particle[1]);
    m_event.add_particle(m_particle[2]);

    // Lepton side: lines 3 (boson), 4 (scattered lepton) and 5 (photon in radiative events).
    int first = 5;
    auto lepton = vertex(1);
    lepton->add_particle_out(m_particle[3]);
    if (is_radiative(m_channel)) first = 6;
    if (is_radiative(m_channel) && is_final_state_radiation(m_channel)) {
      // Line 4 is the lepton after radiation; the one before is not in the record.
      auto before = std::make_shared<GenParticle>(
          m_particle[4]->momentum() + m_particle[5]->momentum(), K(4, 2), 2);
      before->set_generated_mass(P(4, 5));
      lepton->add_particle_out(before);
      m_event.add_vertex(lepton);
      auto radiation = std::make_shared<GenVertex>();
      radiation->add_particle_in(before);
      radiation->add_particle_out(m_particle[4]);
      radiation->add_particle_out(m_particle[5]);
      m_event.add_vertex(radiation);
    } else {
      lepton->add_particle_out(m_particle[4]);
      if (is_radiative(m_channel)) lepton->add_particle_out(m_particle[5]);
      m_event.add_vertex(lepton);
    }

    // Hadron side. Mothers always come earlier in the record, so the vertices are
    // created, and numbered, in an order that follows the history of the event.
    std::vector<GenVertexPtr> order;
    auto hard = vertex(2);
    hard->add_particle_in(m_particle[3]);
    m_end[3] = hard;
    order.push_back(hard);
    for (int i = first; i <= n; ++i) {
      const int mother = K(i, 3);
      // Lines without a mother, or with a line of the lepton side as mother
      if (mother < first || mother >= i) {
        hard->add_particle_out(m_particle[i]);
        continue;
      }
      if (!m_end[mother]) {
        order.push_back(vertex(mother));
        if (V(i, 1) != 0 || V(i, 2) != 0 || V(i, 3) != 0 || V(i, 4) != 0)
          m_end[mother]->set_position(FourVector(m_sign * V(i, 1), V(i, 2), m_sign * V(i, 3), V(i, 4)));
      }
      if (is_string(K(i, 2))) {
        // All partons of a string point to it with K(I,4). For other partons K(I,4) and
        // K(I,5) can be colour connections, so nothing else is taken from them.
        for (int j = first; j < i; ++j)
          if ((K(j, 1) == 11 || K(j, 1) == 12) && K(j, 4) == i && is_parton(K(j, 2)) && !m_end[j]) {
            m_end[mother]->add_particle_in(m_particle[j]);
            m_end[j] = m_end[mother];
          }
      }
      m_end[mother]->add_particle_out(m_particle[i]);
    }
    for (auto& v : order) m_event.add_vertex(v);
  }

  int id(int line) const { return line >= 1 && line <= lujets_.n ? m_particle[line]->id() : 0; }

 private:
  // The vertex where line i ends
  GenVertexPtr vertex(int i) {
    m_end[i] = std::make_shared<GenVertex>();
    m_end[i]->add_particle_in(m_particle[i]);
    return m_end[i];
  }

  GenParticlePtr beam(int i, double pz, double e) const {
    auto p = std::make_shared<GenParticle>(FourVector(0., 0., m_sign * pz, e), K(i, 2), 4);
    p->set_generated_mass(P(i, 5));
    return p;
  }

  GenParticlePtr particle(int i) const {
    const double px = P(i, 1), py = P(i, 2), pz = P(i, 3), m = P(i, 5);
    const int st = status(i);
    // The record is in single precision: take the energy of real particles from momentum and mass.
    const double e = st <= 2 && m >= 0 ? std::sqrt(px * px + py * py + pz * pz + m * m) : P(i, 4);
    auto p = std::make_shared<GenParticle>(FourVector(m_sign * px, py, m_sign * pz, e), pdg_id(K(i, 2)), st);
    p->set_generated_mass(m);
    return p;
  }

  GenEvent& m_event;
  int m_channel;
  double m_sign;
  std::vector<GenParticlePtr> m_particle;
  std::vector<GenVertexPtr> m_end;
};

void open() {
  hshepr_ = {0., 0, 0};
  if (hshepm_.ihepmc == 0) return;
  if (hsonly_.ihsonl != 0) {
    std::cout << " HEPMC3: no output without hadronization (code word FRAG)" << std::endl;
    return;
  }
  run = std::make_shared<GenRunInfo>();
  run->tools().push_back({"DJANGOH", std::string(hshepm_.version, 8).substr(0, std::string(hshepm_.version, 8).find(' ')),
                          "HERACLES, LEPTO, JETSET, SOPHIA"});
  run->set_weight_names({"Default"});
  std::string name(hsoutf_.name, hsoutf_.ich);
  if (hshepm_.ihepmc == 2) {
    name += ".hepmc3.tree.root";
    // HepMC3 loads its ROOT library here, so DJANGOH does not have to link to ROOT.
#ifdef __APPLE__
    const std::string library = "libHepMC3rootIO.dylib";
#else
    const std::string library = "libHepMC3rootIO.so";
#endif
    writer = std::make_shared<WriterPlugin>(name, library, "newWriterRootTreefile", run);
  } else {
    name += ".hepmc3";
    writer = std::make_shared<WriterAscii>(name, run);
  }
  if (writer->failed()) {
    std::cout << " HEPMC3: cannot write " << name << ", execution stopped" << std::endl;
    std::exit(1);
  }
  std::cout << " HEPMC3: events are written to " << name << std::endl;
}

void write(double x, double y, double q2) {
  if (!writer) return;
  const int channel = hschnn_.ichnn;
  if (!complete(channel)) {
    ++hshepr_.nhepsk;
    return;
  }
  GenEvent event(run, Units::GEV, Units::MM);
  event.set_event_number(hepevt_.nevhep);
  event.weights() = {1.};
  EventBuilder builder(event, channel);
  builder.build();

  auto set_int = [&](const char* name, int v) { event.add_attribute(name, std::make_shared<IntAttribute>(v)); };
  auto set_double = [&](const char* name, double v) { event.add_attribute(name, std::make_shared<DoubleAttribute>(v)); };
  // Channel as in the manual: 1 NC, 2 CC, 3 elastic, 6-8 NC with a photon, 12 CC with a photon, ...
  set_int("signal_process_id", channel);
  set_int("IChannel", channel);
  // Kinematics from the scattered lepton, and at the hadronic vertex (after photon radiation)
  const double mpro2 = hsgsw1_.mpro2, gsp = hselab_.sp - mpro2 - hsgsw1_.mei2;
  set_double("trueX", x);
  set_double("trueY", y);
  set_double("trueQ2", q2);
  set_double("trueW2", y * (1. - x) * gsp + mpro2);
  const bool elastic = is_elastic(channel);
  if (!elastic) {
    const double q2h = -hsikp_.ts;
    double xh = x, yh = y;
    if (is_radiative(channel)) {
      const double kp = hselab_.epro * hepevt_.phep[2][3] + hselab_.ppro * hepevt_.phep[2][2];
      xh = q2h / (y * gsp - 2. * kp);
      yh = q2h / xh / gsp;
    }
    set_double("dtrueX", xh);
    set_double("dtrueY", yh);
    set_double("dtrueQ2", q2h);
    set_double("dtrueW2", yh * (1. - xh) * gsp + mpro2);
  }
  const bool sophia = !elastic && sppass_.nspacc == 1;
  event.add_attribute("HadronicModel", std::make_shared<StringAttribute>(elastic ? "elastic" : sophia ? "SOPHIA" : "LEPTO"));
  if (!elastic && !sophia) {
    set_int("dprocess", leptou_.lst[24 - 1]);       // 1 q, 2 qg, 3 qqbar
    set_int("dstruckparton", leptou_.lst[25 - 1]);  // flavour of the struck quark
    set_int("dpartontrck", builder.id(leptou_.lst[26 - 1]));  // and its particle in this event
  }

  // Cross section of the events written so far, in pb: that of HERACLES, less the share of
  // events that were rejected (minimal mass of the remnant) or have no hadronic final state.
  const double all = double(djpass_.npass) + djpass_.nqelas + djpass_.nfaill + djpass_.nfailq +
                     sppass_.nsoph + sppass_.nfailp + hspass_.nrejcw;
  const double written = ++hshepr_.nhepwr;
  const double share = all > written ? written / all : 1.;
  const double relative = hsnume_.sigtot > 0 ? hsnume_.sigtrr / hsnume_.sigtot : 0.;
  hshepr_.sighep = hsnume_.sigtot * share;
  auto xsec = std::make_shared<GenCrossSection>();
  event.set_cross_section(xsec);
  xsec->set_cross_section(1000. * hshepr_.sighep,
                          1000. * hshepr_.sighep * std::sqrt(relative * relative + (1. - share) / written),
                          long(written), long(all));
  writer->write_event(event);
  if (writer->failed()) {
    std::cout << " HEPMC3: writing event " << hepevt_.nevhep << " failed, execution stopped" << std::endl;
    std::exit(1);
  }
}

}  // namespace

void djhepm_(const int* icall, const double* x, const double* y, const double* q2) {
  NoTraps guard;
  if (*icall == 1) open();
  if (*icall == 2) write(*x, *y, *q2);
  if (*icall == 3) writer.reset();  // the destructor closes the file, once
}
