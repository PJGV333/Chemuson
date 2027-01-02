// Servicio químico sobre la API de C++ de RDKit.
//
// Recibe y devuelve JSON por una única función C. Ninguna excepción de C++
// cruza esa frontera. El comportamiento reproduce el worker de la versión
// anterior, con el que se compara en las pruebas.

#include <boost/json/src.hpp>

#include <GraphMol/CoordGen.h>
#include <ForceField/ForceField.h>
#include <GraphMol/CIPLabeler/CIPLabeler.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/chemdraw.h>
#include <GraphMol/Depictor/RDDepictor.h>
#include <GraphMol/Descriptors/MolDescriptors.h>
#include <GraphMol/DistGeomHelpers/Embedder.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/MolFileStereochem.h>
#include <GraphMol/ForceFieldHelpers/MMFF/AtomTyper.h>
#include <GraphMol/ForceFieldHelpers/MMFF/Builder.h>
#include <GraphMol/ForceFieldHelpers/UFF/Builder.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/inchi.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/versions.h>

#include <chrono>
#include <cmath>
#include <functional>
#include <map>
#include <optional>
#include <set>

namespace json = boost::json;
using namespace RDKit;
using json::array;
using json::object;
using json::value;
using json::value_from;

namespace {

using Mol = std::unique_ptr<RWMol>;
using Emit = std::function<void(const object &)>;
using IdMap = std::vector<std::pair<int, unsigned>>;

// --- Lectura tolerante del JSON -----------------------------------------

const value *get(const object &o, const char *key) {
  const value *v = o.if_contains(key);
  return v && !v->is_null() ? v : nullptr;
}

double real(const object &o, const char *key, double fallback = 0.0) {
  const value *v = get(o, key);
  if (!v) return fallback;
  if (v->is_string()) return std::stod(std::string(v->as_string()));
  if (v->is_bool()) return v->as_bool() ? 1.0 : 0.0;
  return v->to_number<double>();
}

int integer(const object &o, const char *key, int fallback = 0) {
  return static_cast<int>(std::trunc(real(o, key, fallback)));
}

bool flag(const object &o, const char *key) {
  const value *v = get(o, key);
  return v && (v->is_bool() ? v->as_bool() : v->is_number() && v->to_number<double>() != 0.0);
}

std::string text(const object &o, const char *key) {
  const value *v = get(o, key);
  return v && v->is_string() ? std::string(v->as_string()) : std::string();
}

std::string trimmed(const std::string &s) {
  const auto a = s.find_first_not_of(" \t\r\n");
  return a == std::string::npos ? "" : s.substr(a, s.find_last_not_of(" \t\r\n") - a + 1);
}

std::string mapped(std::string s, int (*change)(int)) {
  for (char &c : s) c = static_cast<char>(change(static_cast<unsigned char>(c)));
  return s;
}
std::string upper(const std::string &s) { return mapped(trimmed(s), std::toupper); }
std::string lower(const std::string &s) { return mapped(trimmed(s), std::tolower); }

const array &list(const object &o, const char *key) {
  static const array empty;
  const value *v = get(o, key);
  return v && v->is_array() ? v->as_array() : empty;
}

object failure(const std::string &error, const std::string &detail = "") {
  object o{{"ok", false}, {"error", error}};
  if (!detail.empty()) o["detail"] = detail;
  return o;
}

// --- Construcción de la molécula ----------------------------------------

struct Failure : std::runtime_error {
  using std::runtime_error::runtime_error;
};

int atomicNumber(const std::string &raw) {
  std::string symbol = trimmed(raw);
  if (symbol.empty()) return 0;
  symbol = lower(symbol);
  symbol[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(symbol[0])));
  static const std::map<std::string, int> known = [] {
    std::map<std::string, int> m;
    for (int z = 1; z <= 118; ++z) m[PeriodicTable::getTable()->getElementSymbol(z)] = z;
    return m;
  }();
  const auto it = known.find(symbol);
  return it == known.end() ? 0 : it->second;
}

int priority(Bond::BondType type) {
  switch (type) {
    case Bond::AROMATIC: return 5;
    case Bond::TRIPLE: return 4;
    case Bond::DOUBLE: return 3;
    case Bond::SINGLE: return 2;
    case Bond::DATIVE: return 1;
    default: return 0;
  }
}

bool isWedge(const Bond *b) {
  return b->getBondDir() == Bond::BEGINWEDGE || b->getBondDir() == Bond::BEGINDASH;
}

bool isTetrahedral(const Atom *a) {
  return a->getChiralTag() == Atom::CHI_TETRAHEDRAL_CW || a->getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW;
}

std::string prop(const RDProps *item, const char *key) {
  std::string s;
  return item->getPropIfPresent(key, s) ? s : std::string();
}

std::string cipOf(const Atom *a) { return upper(prop(a, "_CIPCode")); }

/// Hace `work` y devuelve a los dobles enlaces la geometría que éste les haya borrado porque una
/// cuña ocupaba el enlace de al lado.
void keepingDoubleBonds(ROMol &mol, const std::function<void()> &work);

/// Percibe la estereoquímica y etiqueta R/S con el algoritmo CIP actual.
void assignCip(ROMol &mol, bool fromBondDirs = false) {
  if (fromBondDirs) {
    try {
      MolOps::assignChiralTypesFromBondDirs(mol, -1, true);
    } catch (const std::exception &) {
    }
  }
  mol.updatePropertyCache(false);
  VECT_INT_VECT rings;
  MolOps::symmetrizeSSSR(mol, rings);
  keepingDoubleBonds(mol, [&] { MolOps::assignStereochemistry(mol, true, true); });
  MolOps::findPotentialStereoBonds(mol);
  CIPLabeler::assignCIPLabels(mol);
}

/// Usa un CIP guardado sólo cuando no hay una cuña que mande el dibujo.
bool selectSavedCip(RWMol &mol, unsigned index, const std::string &expected) {
  if (cipOf(mol.getAtomWithIdx(index)) == expected) return true;
  for (auto tag : {Atom::CHI_TETRAHEDRAL_CW, Atom::CHI_TETRAHEDRAL_CCW}) {
    RWMol candidate(mol);
    candidate.getAtomWithIdx(index)->setChiralTag(tag);
    assignCip(candidate);
    if (cipOf(candidate.getAtomWithIdx(index)) == expected) {
      mol.getAtomWithIdx(index)->setChiralTag(tag);
      assignCip(mol);
      return true;
    }
  }
  return false;
}

std::set<unsigned> directionalAtoms(const ROMol &mol) {
  // Sólo el extremo estrecho de la cuña define su centro.
  std::set<unsigned> found;
  for (const Bond *b : mol.bonds())
    if (isWedge(b)) found.insert(b->getBeginAtomIdx());
  return found;
}

// --- Dobles enlaces E/Z ---------------------------------------------------

struct Config {
  int first, second;
  bool cis;
};
using Configs = std::map<unsigned, Config>;
using Labels = std::map<unsigned, std::string>;
using Ends = std::array<std::vector<int>, 2>;

constexpr double COLLINEAR_SINE = 0.035;
constexpr unsigned MIN_EZ_RING = 8;
/// Un doble enlace del que el documento no dice la geometría.
constexpr const char *SILENT = "_ChemusonSilentEZ";

/// Sustituyentes de cada extremo; vacío si la constitución no admite E/Z.
std::optional<Ends> doubleBondEnds(const ROMol &mol, const Bond *bond) {
  if (bond->getBondType() != Bond::DOUBLE || bond->getIsAromatic()) return {};
  const int index = static_cast<int>(bond->getIdx());
  for (const auto &ring : mol.getRingInfo()->bondRings())
    if (ring.size() < MIN_EZ_RING && std::find(ring.begin(), ring.end(), index) != ring.end()) return {};
  Ends ends;
  const Atom *atoms[] = {bond->getBeginAtom(), bond->getEndAtom()};
  for (int side = 0; side < 2; ++side) {
    const int z = atoms[side]->getAtomicNum();
    if (z != 6 && z != 7 && z != 15 && z != 33) return {};
    for (const Bond *item : mol.atomBonds(atoms[side])) {
      if (item == bond) continue;
      if (item->getBondType() == Bond::DOUBLE || item->getBondType() == Bond::TRIPLE) return {};
      ends[side].push_back(item->getOtherAtomIdx(atoms[side]->getIdx()));
    }
    if (ends[side].empty() || ends[side].size() > 2) return {};
    std::sort(ends[side].begin(), ends[side].end());
  }
  return ends;
}

void setStereo(Bond *bond, const Config &c) {
  bond->setStereoAtoms(c.first, c.second);
  bond->setStereo(c.cis ? Bond::STEREOCIS : Bond::STEREOTRANS);
}

/// Etiqueta CIP de cada configuración. Sin etiqueta, los dos sustituyentes de
/// un extremo son equivalentes y no hay E/Z aunque el dibujo tenga geometría.
Labels cipDoubleBonds(const ROMol &mol, const Configs &configs) {
  RWMol probe(mol);
  for (Bond *bond : probe.bonds()) {
    if (bond->getBondType() != Bond::DOUBLE) continue;
    bond->clearProp("_CIPCode");
    const auto it = configs.find(bond->getIdx());
    if (it == configs.end()) {
      bond->setStereo(Bond::STEREONONE);
    } else {
      setStereo(bond, it->second);
    }
  }
  CIPLabeler::assignCIPLabels(probe);
  Labels labels;
  for (const auto &[index, config] : configs) {
    const std::string label = upper(prop(probe.getBondWithIdx(index), "_CIPCode"));
    if (label == "E" || label == "Z") labels[index] = label;
  }
  return labels;
}

/// Geometría cis/trans que da cada etiqueta. Se repite porque la prioridad de
/// un enlace puede depender de otro.
std::pair<Configs, Labels> configsForLabels(const ROMol &mol, const Labels &targets, const Configs &fixed) {
  Configs configs = fixed;
  for (const auto &[index, label] : targets)
    if (const auto ends = doubleBondEnds(mol, mol.getBondWithIdx(index)))
      configs[index] = {(*ends)[0][0], (*ends)[1][0], true};
  Labels labels;
  for (int attempt = 0; attempt < 4; ++attempt) {
    labels = cipDoubleBonds(mol, configs);
    bool wrong = false;
    for (const auto &[index, label] : labels) {
      const auto target = targets.find(index);
      if (target != targets.end() && target->second != label) {
        configs[index].cis = !configs[index].cis;
        wrong = true;
      }
    }
    if (!wrong) break;
  }
  Configs kept;
  for (const auto &[index, label] : labels) kept[index] = configs[index];
  return {kept, labels};
}

/// Lado de los sustituyentes en las coordenadas; vacío si es ambiguo.
std::optional<Config> drawnConfig(const ROMol &mol, const Bond *bond, const Ends &ends) {
  const Conformer &conf = mol.getConformer();
  const auto begin = conf.getAtomPos(bond->getBeginAtomIdx()), end = conf.getAtomPos(bond->getEndAtomIdx());
  const double ax = end.x - begin.x, ay = end.y - begin.y, axis = std::hypot(ax, ay);
  if (axis < 1e-9) return {};
  bool sides[2];
  for (int side = 0; side < 2; ++side) {
    const auto &origin = side == 0 ? begin : end;
    std::vector<bool> signs;
    for (int index : ends[side]) {
      const auto point = conf.getAtomPos(index);
      const double vx = point.x - origin.x, vy = point.y - origin.y, length = std::hypot(vx, vy);
      if (length < 1e-9) return {};
      const double sine = (ax * vy - ay * vx) / (axis * length);
      if (std::abs(sine) < COLLINEAR_SINE) return {};
      signs.push_back(sine > 0);
    }
    if (signs.size() == 2 && signs[0] == signs[1]) return {};
    sides[side] = signs[0];
  }
  return Config{ends[0][0], ends[1][0], sides[0] == sides[1]};
}

/// ¿Declara el dibujo que no se conoce la geometría de este doble enlace?
bool markedUnspecified(const ROMol &mol, const Bond *bond) {
  if (bond->hasProp("_ChemusonAmbiguousStereo")) return true;
  for (const Atom *atom : {bond->getBeginAtom(), bond->getEndAtom()})
    for (const Bond *item : mol.atomBonds(atom))
      if (item != bond && item->hasProp("_ChemusonAmbiguousStereo")) return true;
  return false;
}

Configs drawnDoubleBonds(const ROMol &mol, const std::set<unsigned> *only = nullptr) {
  Configs configs;
  if (mol.getNumConformers() == 0) return configs;
  for (const Bond *bond : mol.bonds()) {
    if (only && !only->count(bond->getIdx())) continue;
    const auto ends = doubleBondEnds(mol, bond);
    if (!ends || markedUnspecified(mol, bond)) continue;
    if (const auto config = drawnConfig(mol, bond, *ends)) configs[bond->getIdx()] = *config;
  }
  return configs;
}

/// Configuraciones que RDKit ya tiene asignadas.
Configs perceivedDoubleBonds(const ROMol &mol) {
  Configs configs;
  for (const Bond *bond : mol.bonds()) {
    const auto stereo = bond->getStereo();
    const bool cis = stereo == Bond::STEREOZ || stereo == Bond::STEREOCIS;
    const bool trans = stereo == Bond::STEREOE || stereo == Bond::STEREOTRANS;
    const auto &references = bond->getStereoAtoms();
    if ((!cis && !trans) || references.size() != 2) continue;
    if (doubleBondEnds(mol, bond)) configs[bond->getIdx()] = {references[0], references[1], cis};
  }
  return configs;
}

/// RDKit guarda la geometría de un doble enlace dos veces: en él, y en la dirección de los
/// sencillos de al lado. Una cuña usa ese mismo sitio, y al percibir de nuevo desde las direcciones
/// la geometría se pierde, y con ella los centros que dependían de que una rama fuese Z y otra E.
/// Se repone donde hay una cuña que lo explique, y donde vuelve al revés o no vuelve: en un polieno
/// conjugado las direcciones de un enlace sirven a dos dobles, y RDKit no siempre las reparte sin
/// contradecirse.
void keepingDoubleBonds(ROMol &mol, const std::function<void()> &perceive) {
  // Entre dos declarados, las direcciones de los vecinos parecen declarar también el de en medio. Lo que
  // el documento calla sigue callado.
  const auto work = [&] {
    perceive();
    for (Bond *bond : mol.bonds())
      if (bond->hasProp(SILENT) && bond->getStereo() > Bond::STEREOANY) bond->setStereo(Bond::STEREONONE);
  };
  if (!mol.getRingInfo()->isInitialized()) return work();
  const Configs before = perceivedDoubleBonds(mol);
  std::map<unsigned, Atom::ChiralType> centres;
  for (const Atom *atom : mol.atoms())
    if (isTetrahedral(atom)) centres[atom->getIdx()] = atom->getChiralTag();
  work();
  if (before.empty()) return;
  const Configs after = perceivedDoubleBonds(mol);
  // Lo que ha desaparecido y sigue teniendo E/Z no lo borró la química, sino el reparto de direcciones.
  Labels real;
  if (std::any_of(before.begin(), before.end(), [&](const auto &item) { return !after.count(item.first); })) {
    try {
      real = cipDoubleBonds(mol, before);
    } catch (const std::exception &) {
      // Sin letras se queda en lo que se sabe por las cuñas.
    }
  }
  bool restored = false;
  for (const auto &[index, config] : before) {
    Bond *bond = mol.getBondWithIdx(index);
    if (const auto now = after.find(index); now != after.end()) {
      const bool same = (now->second.first == config.first) == (now->second.second == config.second);
      if ((now->second.cis == config.cis) == same) continue;
      setStereo(bond, config);
      restored = true;
      continue;
    }
    bool hidden = real.count(index) > 0;
    for (const Atom *end : {bond->getBeginAtom(), bond->getEndAtom()})
      for (const Bond *near : mol.atomBonds(end)) hidden |= near != bond && isWedge(near);
    if (hidden) setStereo(bond, config);
    restored |= hidden;
  }
  if (!restored) return;
  for (const auto &[index, tag] : centres) {
    Atom *atom = mol.getAtomWithIdx(index);
    if (atom->getChiralTag() == Atom::CHI_UNSPECIFIED) atom->setChiralTag(tag);
  }
}

std::set<unsigned> undefinedDoubleBonds(const ROMol &mol, const Configs &configs) {
  // Todos con la misma etiqueta: si se dejaran al azar, dos ramas iguales sin
  // especificar parecerían distintas entre sí.
  Labels candidates;
  for (const Bond *bond : mol.bonds())
    if (!configs.count(bond->getIdx()) && doubleBondEnds(mol, bond)) candidates[bond->getIdx()] = "Z";
  std::set<unsigned> found;
  if (candidates.empty()) return found;
  try {
    for (const auto &[index, label] : configsForLabels(mol, candidates, configs).second)
      if (candidates.count(index)) found.insert(index);
  } catch (const std::exception &) {
    // Sin letras (una molécula demasiado enredada) no se sabe cuáles admiten E/Z: ninguno está declarado.
    for (const auto &[index, label] : candidates) found.insert(index);
  }
  return found;
}

Labels doubleBondLabels(const ROMol &mol) {
  const Configs configs = perceivedDoubleBonds(mol);
  return configs.empty() ? Labels{} : cipDoubleBonds(mol, configs);
}

/// Marca como «cualquiera» lo que admite E/Z y no está definido: sin la marca,
/// un MOL deja que el lector lo deduzca de las coordenadas.
void markUndefinedDoubleBonds(ROMol &mol) {
  for (unsigned index : undefinedDoubleBonds(mol, perceivedDoubleBonds(mol))) {
    Bond *bond = mol.getBondWithIdx(index);
    bond->setStereo(Bond::STEREOANY);
    bond->setBondDir(Bond::EITHERDOUBLE);
  }
}

/// Fija E/Z desde las etiquetas guardadas y los enlaces dibujados a mano.
void applyDoubleBondStereo(RWMol &mol, const Labels &targets, const std::set<unsigned> &drawn) {
  for (Bond *bond : mol.bonds()) {
    if (bond->getBondType() != Bond::DOUBLE) continue;
    bond->setStereo(Bond::STEREONONE);
    bond->setProp(SILENT, true);
  }
  if (targets.empty() && drawn.empty()) return;
  VECT_INT_VECT rings;
  MolOps::symmetrizeSSSR(mol, rings);
  std::set<unsigned> free;
  for (unsigned index : drawn)
    if (!targets.count(index)) free.insert(index);
  const auto [configs, labels] = configsForLabels(mol, targets, drawnDoubleBonds(mol, &free));
  std::string failed;
  for (const auto &[index, label] : targets) {
    const auto found = labels.find(index);
    if (found != labels.end() && found->second != label)
      failed += (failed.empty() ? "" : ", ") + std::to_string(index);
  }
  if (!failed.empty()) throw Failure("cannot_preserve_double_bond_descriptor:[" + failed + "]");
  for (const auto &[index, config] : configs) {
    Bond *bond = mol.getBondWithIdx(index);
    setStereo(bond, config);
    bond->clearProp(SILENT);
    bond->setProp("_ChemusonStereoEZ", labels.at(index));
  }
  if (!configs.empty()) MolOps::setDoubleBondNeighborDirections(mol);
}

// --- Del grafo a RDKit ------------------------------------------------------

struct Built {
  Mol mol;
  IdMap ids;
  std::string error;
  /// El dibujo traía profundidad: la configuración se lee de la geometría.
  bool spatial = false;

  std::optional<unsigned> index(int id) const {
    for (const auto &[atom, i] : ids)
      if (atom == id) return i;
    return {};
  }
  std::map<int, unsigned> byId;
};

void applyGraphStereo(Built &built, const object &request) {
  RWMol &mol = *built.mol;
  if (built.spatial) {
    // Con coordenadas espaciales la configuración está en la geometría: no
    // hay cuñas que interpretar.
    try {
      MolOps::assignStereochemistryFrom3D(mol);
    } catch (const std::exception &) {
    }
  }
  try {
    MolOps::assignChiralTypesFromBondDirs(mol, -1, true);
  } catch (const std::exception &) {
  }
  // Lo que dicen las cuñas, antes de que nadie lo limpie: percibir la
  // estereoquímica borra la de un centro cuyas ramas parecen iguales, y dos
  // ramas que sólo se diferencian en su Z y su E lo parecen hasta que se aplica
  // la geometría de los dobles enlaces, más abajo.
  std::map<unsigned, Atom::ChiralType> wedged;
  for (const Atom *atom : mol.atoms())
    if (isTetrahedral(atom)) wedged[atom->getIdx()] = atom->getChiralTag();
  // Esta primera pasada deja la molécula en condiciones —valencias al día—
  // y etiqueta lo que ya se pueda etiquetar.
  assignCip(mol);
  // Qué centros fija una cuña se mira **antes** de tocar los dobles
  // enlaces: aplicarlos pone direcciones en los enlaces sencillos de al
  // lado, y entonces ya no se distinguiría una cuña del dibujo de una
  // dirección puesta aquí.
  const auto directional = directionalAtoms(mol);
  Labels targets;
  std::set<unsigned> drawn;
  for (const value &item : list(request, "bonds")) {
    const object &data = item.as_object();
    const std::string expected = upper(text(data, "stereo_ez"));
    if (expected.empty() && !flag(data, "ez_from_drawing")) continue;
    if (!expected.empty() && expected != "E" && expected != "Z")
      throw Failure("unsupported_double_bond_descriptor:" + expected);
    const int a1 = integer(data, "a1_id"), a2 = integer(data, "a2_id");
    const Bond *bond = mol.getBondBetweenAtoms(built.byId.at(a1), built.byId.at(a2));
    if (!bond || bond->getBondType() != Bond::DOUBLE) {
      if (expected.empty()) continue;
      throw Failure("ez_annotation_not_double_bond:" + std::to_string(a1) + ":" + std::to_string(a2));
    }
    if (expected.empty()) {
      drawn.insert(bond->getIdx());
    } else {
      targets[bond->getIdx()] = expected;
    }
  }
  applyDoubleBondStereo(mol, targets, drawn);
  // Se devuelve lo que se limpió antes de tiempo. Si el centro no lo es de
  // verdad, la pasada siguiente lo vuelve a limpiar.
  for (const auto &[index, tag] : wedged) {
    Atom *atom = mol.getAtomWithIdx(index);
    if (atom->getChiralTag() == Atom::CHI_UNSPECIFIED) atom->setChiralTag(tag);
  }
  assignCip(mol);
  // Y ahora los centros. La configuración de un centro puede depender de la
  // geometría de un doble enlace de su rama —dos ramas iguales, una Z y otra
  // E—, así que comprobar el descriptor guardado antes de haber aplicado esa
  // geometría es comprobarlo contra una molécula que todavía no es la del
  // documento: ninguna paridad lo reproduce y el documento se rechaza.
  for (const value &item : list(request, "atoms")) {
    const object &data = item.as_object();
    const std::string expected = upper(text(data, "stereo_cip"));
    if (expected.empty()) continue;
    if (expected != "R" && expected != "S") throw Failure("unsupported_tetrahedral_descriptor:" + expected);
    const int id = integer(data, "id");
    const unsigned index = built.byId.at(id);
    // Lo que fija una cuña manda sobre el descriptor guardado.
    if (directional.count(index) && mol.getAtomWithIdx(index)->hasProp("_CIPCode")) continue;
    if (!selectSavedCip(mol, index, expected))
      throw Failure("cannot_preserve_tetrahedral_descriptor:" + std::to_string(id) + ":" + expected);
  }
  assignCip(mol);
}

/// Un átomo con los hidrógenos fijados al que le faltan enlaces: RDKit lo cuenta como radical,
/// que es como lo lee de un SMILES. Sin decírselo escribiría `Cl`, que es otra molécula, por
/// `[Cl]`. Los aromáticos no: su valencia no se sabe hasta kekulizar.
void stateRadicals(RWMol &mol, const std::vector<unsigned> &declared) {
  if (declared.empty()) return;
  RWMol copy(mol);
  try {
    copy.updatePropertyCache(false);
    MolOps::assignRadicals(copy);
  } catch (const std::exception &) {
    return;
  }
  for (const unsigned index : declared) {
    Atom *atom = mol.getAtomWithIdx(index);
    if (!atom->getIsAromatic()) atom->setNumRadicalElectrons(copy.getAtomWithIdx(index)->getNumRadicalElectrons());
  }
}

Built build(const object &request) {
  Built built;
  const value *rawAtoms = get(request, "atoms"), *rawBonds = get(request, "bonds");
  if ((rawAtoms && !rawAtoms->is_array()) || (rawBonds && !rawBonds->is_array())) {
    built.error = "invalid_graph_payload";
    return built;
  }
  built.mol = std::make_unique<RWMol>();
  RWMol &mol = *built.mol;
  const array &atoms = list(request, "atoms"), &bonds = list(request, "bonds");
  bool placed = false;
  std::vector<unsigned> declared;
  for (const value &item : atoms) {
    const object &data = item.as_object();
    const std::string element = get(data, "element") ? text(data, "element") : "C";
    const int number = atomicNumber(element);
    auto atom = std::make_unique<Atom>(number);
    if (number == 0) atom->setProp("atomLabel", element);
    atom->setFormalCharge(integer(data, "formal_charge"));
    if (const int isotope = integer(data, "isotope")) atom->setIsotope(isotope);
    if (const int radical = integer(data, "radical_electrons"); radical > 0) atom->setNumRadicalElectrons(radical);
    if (const auto cip = text(data, "stereo_cip"); !cip.empty()) atom->setProp("_ChemusonStereoCIP", cip);
    // Los hidrógenos de un heteroátomo aromático: sin ellos no se puede
    // kekulizar un pirrol, un indol ni un imidazol.
    if (get(data, "hydrogens") && !get(data, "hydrogens")->is_null()) {
      atom->setNumExplicitHs(integer(data, "hydrogens"));
      atom->setNoImplicit(true);
    }
    const bool open = atom->getNoImplicit() && atom->getNumRadicalElectrons() == 0;
    const int id = integer(data, "id");
    const unsigned index = mol.addAtom(atom.release(), false, true);
    if (open) declared.push_back(index);
    built.byId[id] = index;
    built.ids.emplace_back(id, index);
    placed |= data.contains("x") || data.contains("y");
  }
  for (const value &item : bonds) {
    const object &data = item.as_object();
    const int a1 = integer(data, "a1_id"), a2 = integer(data, "a2_id");
    const auto first = built.byId.find(a1), second = built.byId.find(a2);
    if (first == built.byId.end() || second == built.byId.end() || first->second == second->second) continue;
    unsigned begin = first->second, end = second->second;
    const std::string style = lower(text(data, "style")), stereo = lower(text(data, "stereo"));
    Bond::BondType type = Bond::SINGLE;
    if (style == "coordination") {
      type = Bond::DATIVE;
      if (get(data, "donor_atom_id") && integer(data, "donor_atom_id") == a2) std::swap(begin, end);
    } else if (flag(data, "is_aromatic")) {
      type = Bond::AROMATIC;
    } else if (const int order = integer(data, "order", 1); order == 2 || order == 3) {
      type = order == 2 ? Bond::DOUBLE : Bond::TRIPLE;
    }
    Bond *bond = mol.getBondBetweenAtoms(begin, end);
    if (!bond) {
      mol.addBond(begin, end, type);
      bond = mol.getBondBetweenAtoms(begin, end);
    } else if (priority(type) > priority(bond->getBondType())) {
      bond->setBondType(type);
    }
    if (get(data, "id")) bond->setProp("_ChemusonBondId", std::to_string(integer(data, "id")));
    if (const auto ez = upper(text(data, "stereo_ez")); !ez.empty()) bond->setProp("_ChemusonStereoEZ", ez);
    const bool plain = stereo.empty() || stereo == "none";
    if (style == "wavy" || stereo == "either") {
      bond->setProp("_ChemusonAmbiguousStereo", std::string("ambiguous_bond_mark"));
      if (type == Bond::SINGLE) bond->setBondDir(Bond::UNKNOWN);
    } else if (stereo == "up" || (plain && style == "wedge")) {
      bond->setBondDir(Bond::BEGINWEDGE);
    } else if (stereo == "down" || (plain && style == "hashed")) {
      bond->setBondDir(Bond::BEGINDASH);
    }
    if (type == Bond::AROMATIC) {
      mol.getAtomWithIdx(begin)->setIsAromatic(true);
      mol.getAtomWithIdx(end)->setIsAromatic(true);
    }
  }
  if (placed) {
    // Una proyección —Haworth, Fischer— dice la estereoquímica con su
    // convenio de dibujo, no con cuñas. Quien la dibuja manda la profundidad
    // de cada átomo en «z», y entonces el conformero es de verdad espacial y
    // la configuración se lee de ahí.
    bool spatial = false;
    for (const value &item : atoms) {
      if (std::abs(real(item.as_object(), "z")) > 1e-9) spatial = true;
    }
    auto conformer = std::make_unique<Conformer>(mol.getNumAtoms());
    conformer->set3D(spatial);
    for (const value &item : atoms) {
      const object &data = item.as_object();
      conformer->setAtomPos(
          built.byId.at(integer(data, "id")),
          {real(data, "x"), real(data, "y"), real(data, "z")});
    }
    mol.addConformer(conformer.release(), true);
    built.spatial = spatial;
  }
  stateRadicals(mol, declared);
  try {
    applyGraphStereo(built, request);
  } catch (const std::exception &e) {
    built.mol.reset();
    built.error = std::string("stereo_assignment_failed:") + e.what();
  }
  return built;
}

// --- Lectores ------------------------------------------------------------

template <class F>
Mol attempt(F read) {
  try {
    return Mol(read());
  } catch (const std::exception &) {
    return nullptr;
  }
}
Mol fromSmiles(const std::string &s) {
  return attempt([&] { return SmilesToMol(s); });
}
/// Un MOL dice E/Z con las coordenadas. RDKit las pasa a direcciones de enlace y de ahí las relee, y en un
/// polieno conjugado puede volver alguna al revés: donde no coinciden, manda el dibujo.
void followDrawnDoubleBonds(ROMol &mol) {
  if (mol.getNumConformers() == 0 || mol.getConformer().is3D()) return;
  mol.updatePropertyCache(false);
  VECT_INT_VECT rings;
  MolOps::symmetrizeSSSR(mol, rings);
  MolOps::assignStereochemistry(mol, true, true);
  const Configs read = perceivedDoubleBonds(mol), drawn = drawnDoubleBonds(mol);
  for (const auto &[index, config] : read) {
    const auto shown = drawn.find(index);
    if (shown == drawn.end()) continue;
    const bool same = (shown->second.first == config.first) == (shown->second.second == config.second);
    if ((shown->second.cis == config.cis) != same) setStereo(mol.getBondWithIdx(index), shown->second);
  }
}

Mol fromMolBlock(const std::string &s, bool sanitize, bool removeHs = true) {
  return attempt([&] {
    Mol mol(MolBlockToMol(s, sanitize, removeHs));
    if (mol) followDrawnDoubleBonds(*mol);
    return mol.release();
  });
}
Mol fromInchi(const std::string &s) {
  return attempt([&] {
    ExtraInchiReturnValues extra;
    return InchiToMol(s, extra);
  });
}

/// InChI de la configuración ya percibida: con coordenadas, InChI volvería a
/// leer las cuñas con sus propios criterios.
std::string inchiOf(const ROMol &mol) {
  RWMol configured(mol);
  configured.clearConformers();
  ExtraInchiReturnValues extra;
  return MolToInchi(configured, extra);
}

// --- Cuñas y representación ------------------------------------------------

std::map<unsigned, Atom::ChiralType> chiralTags(const ROMol &mol) {
  std::map<unsigned, Atom::ChiralType> tags;
  for (const Atom *a : mol.atoms())
    if (isTetrahedral(a)) tags[a->getIdx()] = a->getChiralTag();
  return tags;
}

/// Pone cuñas y dice si, al releer el dibujo, se recuperan todos los centros.
bool wedgeDrawing(ROMol &mol) {
  for (Bond *bond : mol.bonds())
    if (isWedge(bond)) bond->setBondDir(Bond::NONE);
  Chirality::wedgeMolBonds(mol, &mol.getConformer());
  RWMol probe(mol);
  for (Atom *atom : probe.atoms()) atom->setChiralTag(Atom::CHI_UNSPECIFIED);
  MolOps::assignChiralTypesFromBondDirs(probe, -1, true);
  return chiralTags(probe) == chiralTags(mol);
}

void compute2D(ROMol &mol) {
  RDDepict::compute2DCoords(mol, nullptr, true, true, 0, 0, 0, false, false, false);
}

/// Cuántos dobles enlaces con configuración han quedado dibujados con la contraria. Pasa dentro de los
/// macrociclos, donde la plantilla del anillo manda más que el enlace.
unsigned misdrawnDoubleBonds(const ROMol &mol) {
  const Conformer &at = mol.getConformer();
  unsigned wrong = 0;
  for (const Bond *bond : mol.bonds()) {
    const auto stereo = bond->getStereo();
    const auto &ends = bond->getStereoAtoms();
    if (bond->getBondType() != Bond::DOUBLE || stereo <= Bond::STEREOANY || ends.size() != 2) continue;
    if (stereo > Bond::STEREOTRANS) continue;
    const auto a = at.getAtomPos(bond->getBeginAtomIdx()), b = at.getAtomPos(bond->getEndAtomIdx());
    const auto side = [&](int atom) {
      const auto p = at.getAtomPos(atom);
      return (b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x);
    };
    const bool together = side(ends[0]) * side(ends[1]) > 0;
    wrong += together != (stereo == Bond::STEREOZ || stereo == Bond::STEREOCIS);
  }
  return wrong;
}

/// Un sistema de puentes puede salir con un átomo encima de un enlace: dos enlaces del mismo centro en la
/// misma dirección, y ninguna cuña dice nada. Se aparta uno de los dos lo justo para que se vean, y vale si
/// al releer el dibujo están todos los centros.
bool separateStacked(ROMol &mol) {
  const auto stacked = [](const ROMol &m) {
    const Conformer &at = m.getConformer();
    std::vector<unsigned> out;
    for (const Atom *atom : m.atoms()) {
      if (!isTetrahedral(atom)) continue;
      const auto here = at.getAtomPos(atom->getIdx());
      std::vector<std::pair<unsigned, RDGeom::Point3D>> ways;
      for (const Atom *near : m.atomNeighbors(atom)) {
        auto way = at.getAtomPos(near->getIdx()) - here;
        if (way.length() < 1e-3) continue;
        way.normalize();
        for (const auto &other : ways)
          if (way.dotProduct(other.second) > 0.99) out.push_back(atom->getIdx());
        ways.emplace_back(near->getIdx(), way);
      }
    }
    return out;
  };
  for (const double size : {0.3, 0.5, 0.7}) {
    for (int turn = 0; turn < 8; ++turn) {
      RWMol trial(mol);
      const double angle = turn * M_PI / 4 + 0.2;
      for (const unsigned atom : stacked(mol)) {
        auto place = trial.getConformer().getAtomPos(atom);
        place.x += size * std::cos(angle);
        place.y += size * std::sin(angle);
        trial.getConformer().setAtomPos(atom, place);
      }
      if (!stacked(trial).empty() || misdrawnDoubleBonds(trial) > misdrawnDoubleBonds(mol)) continue;
      if (!wedgeDrawing(trial)) continue;
      for (const Atom *atom : mol.atoms())
        mol.getConformer().setAtomPos(atom->getIdx(), trial.getConformer().getAtomPos(atom->getIdx()));
      return wedgeDrawing(mol);
    }
  }
  return false;
}

/// Coordenadas y cuñas que conservan la configuración. Usa CoordGen sólo si
/// con el método habitual algún centro se pierde o algún doble enlace sale
/// al revés, o si se pide más sitio porque dejó átomos uno encima de otro.
void depictWithWedges(ROMol &mol, bool roomy = false) {
  try {
    assignCip(mol);
  } catch (const std::exception &) {
    // Las letras no se pueden calcular en algunas moléculas muy grandes, y para dibujar no hacen falta.
  }
  compute2D(mol);
  const bool wedged = wedgeDrawing(mol);
  const unsigned wrong = misdrawnDoubleBonds(mol);
  if (wedged && wrong == 0 && !roomy) return;
  RWMol candidate(mol);
  const auto keep = [&] {
    if (!wedged && !separateStacked(mol)) wedgeDrawing(mol);
  };
  try {
    CoordGen::addCoords(candidate);
    if (!wedgeDrawing(candidate) && !separateStacked(candidate)) return keep();
    if (misdrawnDoubleBonds(candidate) > wrong) return keep();
  } catch (const std::exception &) {
    return keep();
  }
  mol.clearConformers();
  mol.addConformer(new Conformer(candidate.getConformer()), true);
  wedgeDrawing(mol);
}

const char *descriptorName(Chirality::StereoDescriptor d) {
  using D = Chirality::StereoDescriptor;
  switch (d) {
    case D::Tet_CW: return "Tet_CW";
    case D::Tet_CCW: return "Tet_CCW";
    case D::Bond_Cis: return "Bond_Cis";
    case D::Bond_Trans: return "Bond_Trans";
    case D::Bond_AtropCW: return "Bond_AtropCW";
    case D::Bond_AtropCCW: return "Bond_AtropCCW";
    default: return "NoValue";
  }
}

using Stereo = std::vector<Chirality::StereoInfo>;
Stereo potentialStereo(ROMol &mol) { return Chirality::findPotentialStereo(mol, false, true); }
bool specified(const Chirality::StereoInfo &s) { return s.specified == Chirality::StereoSpecified::Specified; }

std::vector<std::pair<unsigned, std::string>> chiralCenters(ROMol &mol, bool unassigned = false) {
  struct Legacy {
    bool before = Chirality::getUseLegacyStereoPerception();
    Legacy() { Chirality::setUseLegacyStereoPerception(false); }
    ~Legacy() { Chirality::setUseLegacyStereoPerception(before); }
  } modern;
  const Stereo items = potentialStereo(mol);
  boost::dynamic_bitset<> atoms(mol.getNumAtoms()), bonds(mol.getNumBonds());
  for (const auto &item : items) {
    if (item.type == Chirality::StereoType::Atom_Tetrahedral) atoms.set(item.centeredOn);
    if (item.type == Chirality::StereoType::Bond_Double) bonds.set(item.centeredOn);
  }
  if (atoms.none() && bonds.none()) {
    atoms.set();
    bonds.set();
  }
  CIPLabeler::assignCIPLabels(mol, atoms, bonds);
  std::vector<std::pair<unsigned, std::string>> centers;
  for (const auto &item : items) {
    if (item.type != Chirality::StereoType::Atom_Tetrahedral || (!unassigned && !specified(item))) continue;
    std::string code = prop(mol.getAtomWithIdx(item.centeredOn), "_CIPCode");
    if (code.empty())
      code = item.specified == Chirality::StereoSpecified::Unspecified ? "?" : descriptorName(item.descriptor);
    centers.emplace_back(item.centeredOn, code);
  }
  return centers;
}

array endsOf(const ROMol &mol, unsigned index) {
  const Bond *b = mol.getBondWithIdx(index);
  return {b->getBeginAtomIdx(), b->getEndAtomIdx()};
}

object visualMetadata(ROMol &mol) {
  std::vector<std::pair<unsigned, std::string>> centers;
  try {
    assignCip(mol);
    centers = chiralCenters(mol);
  } catch (const std::exception &) {
  }
  array chiral, tetrahedral, bonds, stereoBonds;
  for (const auto &[index, label] : centers) {
    if (label == "R" || label == "S") chiral.push_back(object{{"atom_idx", index}, {"cip", label}});
    if (!label.empty()) tetrahedral.push_back(object{{"atom_index", index}, {"cip", label}});
  }
  Labels labels;
  try {
    labels = doubleBondLabels(mol);
  } catch (const std::exception &) {
  }
  for (const auto &[index, label] : labels) {
    const Bond *b = mol.getBondWithIdx(index);
    const auto begin = b->getBeginAtomIdx(), end = b->getEndAtomIdx();
    bonds.push_back(object{{"begin_atom_index", begin}, {"end_atom_index", end}, {"stereo", label}});
    stereoBonds.push_back(object{{"begin_atom_idx", begin}, {"end_atom_idx", end}, {"stereo", label}});
  }
  int wedges = 0;
  for (const Bond *b : mol.bonds()) wedges += isWedge(b);
  return {{"chiral_center_count", centers.size()},
          {"chiral_centers", chiral},
          {"stereo_bonds", stereoBonds},
          {"wedge_bond_count", wedges},
          {"has_wedged_bonds", wedges > 0},
          {"tetrahedral_centers", tetrahedral},
          {"double_bond_stereo", bonds}};
}

/// Centros CIP y descriptores E/Z de la molécula recibida.
object visualStereo(ROMol &mol) {
  assignCip(mol);
  array centers, bonds, descriptors;
  for (const auto &[index, label] : chiralCenters(mol)) centers.push_back(array{index, label});
  for (const auto &[index, label] : doubleBondLabels(mol)) {
    const Bond *b = mol.getBondWithIdx(index);
    bonds.push_back(value(label));
    descriptors.push_back(object{
        {"begin_atom_index", b->getBeginAtomIdx()}, {"end_atom_index", b->getEndAtomIdx()}, {"stereo", label}});
  }
  return {{"chiral_centers", centers}, {"double_bond_stereo", bonds}, {"double_bond_descriptors", descriptors}};
}

/// Lo que R/S y E/Z no cuentan del dibujo; sin modificar `mol`.
object drawingDetails(const ROMol &mol) {
  RWMol probe(mol);
  array unspecified, unlabeled, fragments;
  for (const auto &item : potentialStereo(probe)) {
    if (item.type != Chirality::StereoType::Atom_Tetrahedral) continue;
    if (item.specified == Chirality::StereoSpecified::Unspecified) {
      unspecified.push_back(item.centeredOn);
    } else if (!probe.getAtomWithIdx(item.centeredOn)->hasProp("_CIPCode")) {
      unlabeled.push_back(item.centeredOn);
    }
  }
  std::vector<std::vector<int>> indices;
  MolOps::getMolFrags(probe, indices);
  const auto parts = MolOps::getMolFrags(probe, false);
  for (size_t i = 0; i < parts.size(); ++i) {
    // Se relee para que no dependa del orden de los átomos.
    const Mol parsed = fromSmiles(MolToSmiles(*parts[i]));
    fragments.push_back(array{value_from(indices[i]), parsed ? MolToSmiles(*parsed) : std::string()});
  }
  return {{"unspecified_centers", unspecified}, {"unlabeled_centers", unlabeled}, {"fragments", fragments}};
}

/// `[átomo, átomo, "E"|"Z"|""]` de cada doble enlace que admite E/Z.
array drawnDescriptors(const ROMol &mol) {
  Configs configs = drawnDoubleBonds(mol);
  Labels labels = configs.empty() ? Labels{} : cipDoubleBonds(mol, configs);
  std::erase_if(configs, [&](const auto &item) { return !labels.count(item.first); });
  for (unsigned index : undefinedDoubleBonds(mol, configs)) labels[index] = "";
  array found;
  for (const auto &[index, label] : labels) {
    array item = endsOf(mol, index);
    item.push_back(value(label));
    found.push_back(item);
  }
  return found;
}

// --- Órdenes de texto y grafo ------------------------------------------------

Mol readText(const object &request, std::string &format) {
  format = get(request, "format") ? lower(text(request, "format")) : "smiles";
  const std::string source = text(request, "value");
  if (source.empty()) throw Failure("empty_input");
  Mol mol;
  if (format == "molblock") {
    mol = fromMolBlock(source, false);
  } else if (format == "inchi") {
    mol = fromInchi(source);
  } else {
    mol = fromSmiles(source);
  }
  if (!mol) throw Failure("invalid_input");
  return mol;
}

object textMode(const object &request) {
  std::string format;
  const Mol mol = readText(request, format);
  object result = visualStereo(*mol);
  result["ok"] = true;
  result["stereo_metadata"] = visualMetadata(*mol);
  return result;
}

/// Los elementos a los que ChemUSON deduce hidrógenos por su cuenta. En el
/// resto —los halógenos, los metales— un hidrógeno implícito se perdería al
/// escribir el bloque, porque el formato lo deja a las reglas de valencia del
/// lector. Para no perder química, se dibujan.
bool completesWithHydrogen(const Atom &atom) {
  switch (atom.getAtomicNum()) {
    case 5:   // B
    case 6:   // C
    case 7:   // N
    case 8:   // O
    case 14:  // Si
    case 15:  // P
    case 16:  // S
      return true;
    default:
      return false;
  }
}

void drawLostHydrogens(RWMol &mol) {
  std::vector<unsigned int> which;
  for (const Atom *atom : mol.atoms()) {
    if (!completesWithHydrogen(*atom) && atom->getTotalNumHs() > 0) which.push_back(atom->getIdx());
  }
  if (which.empty()) return;
  MolOps::addHs(mol, false, false, &which);
}

object toMolblock(const object &request) {
  std::string format;
  const Mol mol = readText(request, format);
  try {
    if (format != "molblock") {
      drawLostHydrogens(*mol);
      if (mol->getNumConformers() == 0) depictWithWedges(*mol, flag(request, "roomy"));
      markUndefinedDoubleBonds(*mol);
    }
    const object metadata = visualMetadata(*mol);
    // V2000 no tiene enlaces dativos, y con uno RDKit pasa a V3000. Van como sencillos y se
    // dice aparte cuáles son y quién dona.
    //
    // Los dobles enlaces de un anillo aromático se reparten antes: con la flecha convertida en raya, al
    // nitrógeno de una piridina unida le sobra un enlace y el reparto ya no sale.
    const auto isDative = [](const Bond *bond) { return bond->getBondType() == Bond::DATIVE; };
    if (std::any_of(mol->beginBonds(), mol->endBonds(), isDative)) MolOps::Kekulize(*mol);
    array dative, hydrogens;
    for (const Atom *atom : mol->atoms()) hydrogens.push_back(atom->getTotalNumHs());
    for (Bond *bond : mol->bonds()) {
      if (bond->getBondType() != Bond::DATIVE) continue;
      const Atom *donor = bond->getBeginAtom(), *metal = bond->getEndAtom();
      dative.push_back(array{donor->getIdx(), metal->getIdx(), donor->getTotalNumHs(), metal->getTotalNumHs()});
      bond->setBondType(Bond::SINGLE);
    }
    // Con centros racémicos o relativos RDKit escribe V3000, que es de donde se viene. El documento no
    // los guarda; quien lee el archivo lo avisa.
    mol->setStereoGroups({});
    const std::string block = MolToMolBlock(*mol);
    return {{"ok", true}, {"molblock", block}, {"metadata", metadata}, {"dative", dative},
            {"hydrogens", hydrogens}};
  } catch (const std::exception &e) {
    return failure("molblock_failed", e.what());
  }
}

object depict(const ROMol &mol, const char *source, const std::function<void(ROMol &)> &draw) {
  const auto lost = [&](const char *error) {
    return object{{"source", source}, {"ok", false}, {"error", error}, {"metadata", {{"depictor", source}}}};
  };
  try {
    RWMol candidate(mol);
    candidate.clearConformers();
    draw(candidate);
    if (candidate.getNumConformers() == 0) return lost("no_conformer");
    try {
      assignCip(candidate);
    } catch (const std::exception &) {
    }
    bool keeps = true;
    try {
      keeps = wedgeDrawing(candidate);
      markUndefinedDoubleBonds(candidate);
    } catch (const std::exception &) {
      keeps = true;
    }
    if (!keeps) return lost("stereo_lost_in_drawing");
    const std::string block = MolToMolBlock(candidate);
    object metadata = visualMetadata(candidate);
    metadata["depictor"] = source;
    return {{"source", source}, {"ok", true}, {"molblock", block}, {"metadata", metadata}};
  } catch (const std::exception &e) {
    object result = lost("depiction_failed");
    result["metadata"] = object{{"detail", e.what()}};
    return result;
  }
}

object depictCandidates(const object &request) {
  const std::string smiles = trimmed(text(request, "smiles"));
  if (smiles.empty()) return failure("empty_input");
  const Mol mol = fromSmiles(smiles);
  if (!mol) return failure("invalid_input");
  array candidates;
  candidates.push_back(depict(*mol, "rdcoordgen", [](ROMol &m) { CoordGen::addCoords(m); }));
  candidates.push_back(depict(*mol, "rddepictor_compute2d", compute2D));
  return {{"ok", true},
          {"candidates", candidates},
          {"diagnostics",
           {{"atom_count", mol->getNumAtoms()},
            {"bond_count", mol->getNumBonds()},
            {"target_bond_length", real(request, "target_bond_length", 40.0)}}}};
}

Built require(const object &request) {
  Built built = build(request);
  if (!built.mol) throw Failure(built.error.empty() ? "invalid_graph" : built.error);
  return built;
}

object stereoExtract(const object &request) {
  const Built built = require(request);
  object result;
  try {
    result = visualStereo(*built.mol);
  } catch (const std::exception &e) {
    return failure("visual_stereo_failed", e.what());
  }
  try {
    result["details"] = drawingDetails(*built.mol);
  } catch (const std::exception &) {
    result["details"] = object{};
  }
  try {
    result["double_bonds"] = drawnDescriptors(*built.mol);
  } catch (const std::exception &e) {
    return failure("double_bond_stereo_failed", e.what());
  }
  result["ok"] = true;
  return result;
}

/// Coloca los átomos de `place` alrededor de los demás, que no se mueven.
void placeAtoms(ROMol &mol, const IdMap &ids, const array &place) {
  std::set<int> free;
  for (const value &id : place) free.insert(static_cast<int>(id.to_number<double>()));
  const std::vector<RDGeom::Point3D> before = mol.getConformer().getPositions();
  RDGeom::INT_POINT2D_MAP fixed;
  std::vector<bool> stays(before.size(), true);
  for (const auto &[id, index] : ids) {
    if (free.count(id)) {
      stays[index] = false;
    } else {
      fixed[index] = RDGeom::Point2D(before[index].x, before[index].y);
    }
  }
  RDDepict::compute2DCoords(mol, &fixed, false, true);
  Conformer &conf = mol.getConformer();
  for (size_t i = 0; i < before.size(); ++i)
    if (stays[i]) conf.setAtomPos(i, before[i]);
}

object graphToMolblock(const object &request) {
  const Built built = require(request);
  try {
    if (const array &place = list(request, "place"); !place.empty()) placeAtoms(*built.mol, built.ids, place);
    markUndefinedDoubleBonds(*built.mol);
    return {{"ok", true}, {"molblock", MolToMolBlock(*built.mol, true, -1, true, flag(request, "v3000"))}};
  } catch (const std::exception &e) {
    return failure("molblock_failed", e.what());
  }
}

std::string unreadable(const std::string &smiles) {
  if (!smiles.empty() && fromSmiles(smiles)) return "";
  return "invalid_smiles: RDKit no puede leer el SMILES generado (" + smiles.substr(0, 200) + ")";
}

/// Los átomos del documento en el orden en que los ha escrito el último SMILES.
array writtenOrder(const Built &built) {
  std::map<unsigned, int> ids;
  for (const auto &[id, index] : built.ids) ids[index] = id;
  std::vector<unsigned> written;
  built.mol->getPropIfPresent(common_properties::_smilesAtomOutputOrder, written);
  array out;
  for (const unsigned index : written) out.push_back(ids.count(index) ? ids[index] : 0);
  return out;
}

object graphToSmiles(const object &request) {
  const Built built = require(request);
  std::string smiles;
  try {
    smiles = MolToSmiles(*built.mol);
  } catch (const std::exception &e) {
    return failure("smiles_failed", e.what());
  }
  const std::string error = unreadable(smiles);
  return error.empty() ? object{{"ok", true}, {"smiles", smiles}, {"order", writtenOrder(built)}} : failure(error);
}

object validateSmiles(const object &request) {
  const std::string error = unreadable(text(request, "value"));
  return error.empty() ? object{{"ok", true}} : failure(error);
}

object graphToInchi(const object &request) {
  const Built built = require(request);
  try {
    const std::string inchi = inchiOf(*built.mol);
    return {{"ok", true}, {"inchi", inchi}, {"inchikey", inchi.empty() ? "" : InchiToInchiKey(inchi)}};
  } catch (const std::exception &e) {
    return failure("inchi_failed", e.what());
  }
}

// --- CML --------------------------------------------------------------------

struct Parity {
  std::vector<int> references;
  int sign;
};

/// `atomParity`: el signo es el del determinante |1; x; y; z| de los cuatro
/// átomos, con el propio centro en lugar de un sustituyente que falte.
std::map<unsigned, Parity> cmlParities(const ROMol &mol) {
  std::map<unsigned, Parity> parities;
  for (const Atom *atom : mol.atoms()) {
    if (!isTetrahedral(atom)) continue;
    std::vector<int> around;
    for (const Bond *b : mol.atomBonds(atom)) around.push_back(b->getOtherAtomIdx(atom->getIdx()));
    if (around.size() != 3 && around.size() != 4) continue;
    if (around.size() == 3) around.push_back(atom->getIdx());
    parities[atom->getIdx()] = {around, atom->getChiralTag() == Atom::CHI_TETRAHEDRAL_CW ? 1 : -1};
  }
  return parities;
}

object cmlStereo(const object &request) {
  const Built built = require(request);
  array bonds, parities;
  for (const auto &[index, c] : perceivedDoubleBonds(*built.mol)) {
    const Bond *b = built.mol->getBondWithIdx(index);
    bonds.push_back(array{c.first, b->getBeginAtomIdx(), b->getEndAtomIdx(), c.second, c.cis});
  }
  for (const auto &[index, p] : cmlParities(*built.mol))
    parities.push_back(array{index, value_from(p.references), p.sign});
  return {{"ok", true}, {"parities", parities}, {"double_bonds", bonds}};
}

object stereoSummary(ROMol &mol) {
  VECT_INT_VECT rings;
  MolOps::symmetrizeSSSR(mol, rings);
  int centers = 0;
  for (const auto &item : potentialStereo(mol))
    centers += item.type == Chirality::StereoType::Atom_Tetrahedral && specified(item);
  return {{"centers", centers}, {"double_bonds", doubleBondLabels(mol).size()}};
}

/// Relee un texto químico y lo compara con el grafo del que salió.
object compareStereo(const object &request) {
  const Built source = require(request);
  const std::string kind = text(request, "format"), target = text(request, "target");
  Mol read;
  if (kind == "cml") {
    if (const value *graph = get(request, "target"); graph && graph->is_object())
      read = std::move(build(graph->as_object()).mol);
  } else if (kind == "mol") {
    read = fromMolBlock(target, true, false);
  } else if (kind == "inchi") {
    read = fromInchi(target);
  } else {
    read = fromSmiles(target);
  }
  if (!read) return failure("unreadable_result");
  const object before = stereoSummary(*source.mol), after = stereoSummary(*read);
  return {{"ok", true}, {"source", before}, {"target", after}, {"same", inchiOf(*source.mol) == inchiOf(*read)}};
}

/// ¿Es par la permutación entre dos listas? Vacío si no son los mismos.
std::optional<bool> sameOrder(const std::vector<int> &first, const std::vector<int> &second) {
  if (std::set<int>(first.begin(), first.end()).size() != first.size() || first.size() != second.size()) return {};
  std::vector<size_t> positions;
  for (int item : first) {
    const auto it = std::find(second.begin(), second.end(), item);
    if (it == second.end()) return {};
    positions.push_back(it - second.begin());
  }
  int inversions = 0;
  for (size_t i = 0; i < positions.size(); ++i)
    for (size_t j = i + 1; j < positions.size(); ++j) inversions += positions[i] > positions[j];
  return inversions % 2 == 0;
}

array cipCodes(const ROMol &mol) {
  array codes;
  for (const Atom *atom : mol.atoms())
    if (const std::string code = cipOf(atom); code == "R" || code == "S") codes.push_back(array{atom->getIdx(), code});
  return codes;
}

/// Traduce `atomParity` y `bondStereo` a R/S, E/Z y cuñas, y devuelve también
/// lo que muestra el dibujo para poder compararlos.
object cmlStereoRead(const object &request) {
  const Built drawn = require(request);
  RWMol mol(*drawn.mol);
  for (Atom *atom : mol.atoms()) {
    atom->setChiralTag(Atom::CHI_UNSPECIFIED);
    atom->clearProp("_CIPCode");
  }
  for (Bond *bond : mol.bonds()) bond->setBondDir(Bond::NONE);
  int invalid = 0;
  const auto number = [](const value &v) { return static_cast<int>(v.to_number<double>()); };
  std::vector<std::pair<unsigned, std::vector<Parity>>> wanted;
  for (const value &item : list(request, "parities")) {
    const array &entry = item.as_array();
    const unsigned index = number(entry.at(0));
    const int sign = number(entry.at(2));
    Atom *atom = mol.getAtomWithIdx(index);
    if ((atom->getDegree() != 3 && atom->getDegree() != 4) || sign == 0) {
      ++invalid;
      continue;
    }
    Parity parity{{}, sign};
    for (const value &reference : entry.at(1).as_array()) parity.references.push_back(number(reference));
    auto it = std::find_if(wanted.begin(), wanted.end(), [&](const auto &w) { return w.first == index; });
    if (it == wanted.end()) it = wanted.insert(wanted.end(), {index, {}});
    it->second.push_back(parity);
    atom->setChiralTag(Atom::CHI_TETRAHEDRAL_CCW);
  }
  const auto reference = wanted.empty() ? std::map<unsigned, Parity>{} : cmlParities(mol);
  array conflicts;
  for (const auto &[index, declarations] : wanted) {
    Atom *atom = mol.getAtomWithIdx(index);
    const auto found = reference.find(index);
    const Parity known = found == reference.end() ? Parity{{}, 0} : found->second;
    // El signo depende del orden: sólo se comparan llevadas al mismo orden.
    std::set<bool> inverted;
    for (const Parity &parity : declarations) {
      if (const auto same = sameOrder(parity.references, known.references)) {
        inverted.insert((parity.sign == known.sign) != *same);
      } else {
        ++invalid;
      }
    }
    if (inverted.size() != 1) {
      atom->setChiralTag(Atom::CHI_UNSPECIFIED);
      if (!inverted.empty()) conflicts.push_back(array{index, declarations.size()});
    } else if (*inverted.begin()) {
      atom->invertChirality();
    }
  }
  Configs configs;
  for (const value &item : list(request, "double_bonds")) {
    const array &entry = item.as_array();
    int first = number(entry.at(0)), begin = number(entry.at(1)), end = number(entry.at(2)),
        second = number(entry.at(3));
    Bond *bond = mol.getBondBetweenAtoms(begin, end);
    if (!bond || !mol.getBondBetweenAtoms(first, begin) || !mol.getBondBetweenAtoms(second, end) ||
        !doubleBondEnds(mol, bond)) {
      ++invalid;
      continue;
    }
    if (static_cast<int>(bond->getBeginAtomIdx()) != begin) std::swap(first, second);
    const Config config{first, second, entry.at(4).is_bool() ? entry.at(4).as_bool() : number(entry.at(4)) != 0};
    configs[bond->getIdx()] = config;
    setStereo(bond, config);
  }
  if (!configs.empty()) MolOps::setDoubleBondNeighborDirections(mol);
  assignCip(mol);
  const Labels labels = configs.empty() ? Labels{} : cipDoubleBonds(mol, configs);
  object result{{"ok", true}, {"invalid", invalid}, {"conflicts", conflicts}};
  if (flag(request, "depict")) {
    array unspecified, positions;
    for (const Bond *bond : mol.bonds())
      if (!configs.count(bond->getIdx()) && doubleBondEnds(mol, bond)) unspecified.push_back(endsOf(mol, bond->getIdx()));
    depictWithWedges(mol);
    for (const auto &p : mol.getConformer().getPositions()) positions.push_back(array{p.x, p.y});
    result["unspecified"] = unspecified;
    result["positions"] = positions;
  } else {
    wedgeDrawing(mol);
  }
  array ez, wedges;
  for (const auto &[index, label] : labels) {
    array item = endsOf(mol, index);
    item.push_back(value(label));
    ez.push_back(item);
  }
  for (const Bond *b : mol.bonds()) {
    if (!isWedge(b)) continue;
    array item = endsOf(mol, b->getIdx());
    item.push_back(value(b->getBondDir() == Bond::BEGINWEDGE ? "wedge" : "hashed"));
    wedges.push_back(item);
  }
  result["cip"] = cipCodes(mol);
  result["ez"] = ez;
  result["wedges"] = wedges;
  result["drawn_cip"] = cipCodes(*drawn.mol);
  result["drawn_ez"] = drawnDescriptors(*drawn.mol);
  return result;
}

// --- Propiedades --------------------------------------------------------------

object descriptorsOf(const ROMol &mol) {
  double logp = 0, refractivity = 0;
  Descriptors::calcCrippenDescriptors(mol, logp, refractivity);
  const int donors = Descriptors::calcNumHBD(mol), acceptors = Descriptors::calcNumHBA(mol);
  const double weight = Descriptors::calcAMW(mol);
  return {{"logp", logp},
          {"tpsa", Descriptors::calcTPSA(mol)},
          {"hbd", donors},
          {"hba", acceptors},
          {"rotatable_bonds", Descriptors::calcNumRotatableBonds(mol)},
          {"heavy_atoms", mol.getNumHeavyAtoms()},
          {"molecular_weight", weight},
          {"lipinski_violations", (weight > 500.0) + (logp > 5.0) + (donors > 5) + (acceptors > 10)}};
}

object graphDescriptors(const object &request) {
  const Built built = require(request);
  try {
    MolOps::sanitizeMol(*built.mol);
    return {{"ok", true}, {"descriptors", descriptorsOf(*built.mol)}};
  } catch (const std::exception &e) {
    return failure("descriptors_failed", e.what());
  }
}

/// Todo lo que muestra el panel de propiedades, en una sola petición. Cada
/// parte puede faltar sin impedir las demás.
/// Composición y patrón isotópico a resolución unidad: por cada masa nominal,
/// la masa media de sus isotopólogos y su intensidad respecto del mayor.
void massSpectrum(const RWMol &mol, object &result) {
  const PeriodicTable &table = *PeriodicTable::getTable();
  std::map<int, unsigned> natural;
  std::map<std::string, unsigned> composition;
  std::map<std::pair<int, unsigned>, unsigned> labelled;
  double fixed = 0;
  int charge = 0;
  for (const Atom *atom : mol.atoms()) {
    charge += atom->getFormalCharge();
    const int number = atom->getAtomicNum();
    const unsigned hydrogens = atom->getTotalNumHs();
    if (hydrogens) composition["H"] += hydrogens, natural[1] += hydrogens;
    if (!number) throw Failure("unknown_element");
    composition[table.getElementSymbol(number)] += 1;
    if (atom->getIsotope()) {
      const double mass = table.getMassForIsotope(number, atom->getIsotope());
      // RDKit da cero de un isótopo que no conoce, y cero no es una masa.
      if (mass <= 0) throw Failure("unknown_isotope");
      fixed += mass;
      labelled[{number, atom->getIsotope()}] += 1;
    } else {
      natural[number] += 1;
    }
  }
  struct Peak {
    double share = 0, mass = 0;
  };
  // Clave: neutrones de más respecto del isótopo de partida.
  std::map<int, Peak> pattern{{0, {1.0, 0.0}}};
  for (const auto &[number, count] : natural) {
    const int common = table.getMostCommonIsotope(number);
    std::map<int, Peak> isotopes;
    for (int a = std::max(1, common - 40); a <= common + 40; ++a) {
      const double share = table.getAbundanceForIsotope(number, a) / 100.0;
      if (share > 0) isotopes[a - common] = {share, table.getMassForIsotope(number, a)};
    }
    if (isotopes.empty()) isotopes[0] = {1.0, table.getMostCommonIsotopeMass(number)};
    for (unsigned i = 0; i < count; ++i) {
      std::map<int, Peak> next;
      double top = 0;
      for (const auto &[shift, peak] : pattern) {
        for (const auto &[extra, isotope] : isotopes) {
          Peak &sum = next[shift + extra];
          const double share = peak.share * isotope.share;
          sum.mass = (sum.mass * sum.share + (peak.mass + isotope.mass) * share) / (sum.share + share);
          sum.share += share;
          top = std::max(top, sum.share);
        }
      }
      std::erase_if(next, [&](const auto &item) { return item.second.share < top * 1e-9; });
      pattern = std::move(next);
    }
  }
  double top = 0;
  for (const auto &[shift, peak] : pattern) top = std::max(top, peak.share);
  constexpr double electron = 0.000548579909;
  // m/z sólo lo tiene una especie con carga, y de varias piezas sueltas no hay una especie.
  const size_t pieces = MolOps::getMolFrags(mol).size();
  const double divisor = charge && pieces == 1 ? std::abs(charge) : 1;
  array peaks;
  for (const auto &[shift, peak] : pattern) {
    const double percent = 100 * peak.share / top;
    if (percent < 0.5) continue;
    peaks.push_back(object{{"mz", (peak.mass + fixed - charge * electron) / divisor},
                           {"mass", peak.mass + fixed - charge * electron},
                           {"percent", percent}});
  }
  object counts;
  for (const auto &[symbol, count] : composition) counts[symbol] = count;
  array isotopes;
  for (const auto &[key, count] : labelled)
    isotopes.push_back(object{{"element", table.getElementSymbol(key.first)},
                              {"isotope", key.second},
                              {"count", count},
                              {"mass", table.getMassForIsotope(key.first, key.second)}});
  result["composition"] = counts;
  result["isotopes"] = isotopes;
  result["charge"] = charge;
  result["pieces"] = pieces;
  result["peaks"] = peaks;
}

object graphSummary(const object &request) {
  const Built built = require(request);
  object result{{"ok", true}};
  const auto part = [&](const char *name, const std::function<value()> &compute) {
    try {
      result[name] = compute();
    } catch (const std::exception &e) {
      result[std::string(name) + "_error"] = std::string(e.what());
    }
  };
  part("smiles", [&]() -> value {
    const std::string smiles = MolToSmiles(*built.mol);
    result["order"] = writtenOrder(built);
    return value(smiles);
  });
  part("inchi", [&]() -> value {
    const std::string inchi = inchiOf(*built.mol);
    result["inchikey"] = inchi.empty() ? "" : InchiToInchiKey(inchi);
    return value(inchi);
  });
  part("descriptors", [&]() -> value {
    RWMol clean(*built.mol);
    MolOps::sanitizeMol(clean);
    result["formula"] = Descriptors::calcMolFormula(clean);
    result["exact_mass"] = Descriptors::calcExactMW(clean);
    result["rings"] = clean.getRingInfo()->numRings();
    // Cuántos átomos da RDKit por aromáticos con su propio modelo. Sirve
    // para comparar modelos de aromaticidad, que son convenios distintos.
    unsigned aromatic = 0;
    for (const Atom *atom : clean.atoms())
      if (atom->getIsAromatic()) ++aromatic;
    result["aromatic_atoms"] = aromatic;
    // Y cuáles son, por el identificador del documento: contar los mismos no
    // es señalar los mismos, y comparar dos modelos de aromaticidad pide
    // saber de qué átomo y de qué enlace habla cada uno.
    array aromaticAtoms, aromaticBonds;
    for (const auto &[id, index] : built.ids)
      if (clean.getAtomWithIdx(index)->getIsAromatic()) aromaticAtoms.push_back(id);
    for (const Bond *bond : clean.bonds()) {
      if (!bond->getIsAromatic()) continue;
      const std::string id = prop(bond, "_ChemusonBondId");
      if (!id.empty()) aromaticBonds.push_back(std::stoi(id));
    }
    result["aromatic_atom_ids"] = aromaticAtoms;
    result["aromatic_bond_ids"] = aromaticBonds;
    result["fraction_csp3"] = Descriptors::calcFractionCSP3(clean);
    massSpectrum(clean, result);
    return descriptorsOf(clean);
  });
  return result;
}

// --- Coordenadas 2D -------------------------------------------------------------

/// Sanitiza hasta donde permita el dibujo.
std::string prepareDepiction(RWMol &mol) {
  try {
    MolOps::sanitizeMol(mol);
    return "sanitize";
  } catch (const std::exception &) {
  }
  try {
    mol.updatePropertyCache(false);
  } catch (const std::exception &) {
  }
  try {
    unsigned failed = 0;
    MolOps::sanitizeMol(mol, failed, MolOps::SANITIZE_ALL ^ MolOps::SANITIZE_KEKULIZE);
    return "sanitize_without_kekulize";
  } catch (const std::exception &) {
  }
  try {
    MolOps::setAromaticity(mol);
    return "set_aromaticity_only";
  } catch (const std::exception &) {
    return "unsanitized";
  }
}

object clean2d(const object &request) {
  const Built built = require(request);
  RWMol &mol = *built.mol;
  if (mol.getNumAtoms() == 0) return failure("empty_graph");
  try {
    const std::string method = prepareDepiction(mol);
    for (const auto &[id, index] : built.ids) mol.getAtomWithIdx(index)->setProp("_chemuson_id", id);
    object positions;
    RWMol bare(mol);
    MolOps::removeHs(bare, MolOps::RemoveHsParameters(), false);
    ROMol &target = bare.getNumAtoms() > 0 && bare.getNumAtoms() < mol.getNumAtoms() ? static_cast<ROMol &>(bare) : mol;
    compute2D(target);
    const Conformer &conf = target.getConformer();
    for (const Atom *atom : target.atoms()) {
      int id = 0;
      if (!atom->getPropIfPresent("_chemuson_id", id)) continue;
      const auto p = conf.getAtomPos(atom->getIdx());
      positions[std::to_string(id)] = array{p.x, p.y, 0.0};
    }
    return {{"ok", true},
            {"positions", positions},
            {"metadata", {{"source", "rdkit"}, {"method", "compute2dcoords:" + method}}}};
  } catch (const std::exception &e) {
    return failure("clean2d_failed", e.what());
  }
}

// --- Modelos 3D -------------------------------------------------------------------

using Targets = std::map<std::string, std::string>;

/// Varias representaciones de la misma molécula, cada una con las cuñas que
/// conservan su configuración. Las que perderían algún centro no se devuelven.
object redraw(const object &request) {
  const Built built = require(request);
  RWMol &mol = *built.mol;
  if (mol.getNumAtoms() == 0) return failure("empty_graph");
  const std::map<unsigned, Atom::ChiralType> wanted = chiralTags(mol);
  const std::string method = prepareDepiction(mol);
  for (const auto &[index, tag] : wanted) mol.getAtomWithIdx(index)->setChiralTag(tag);
  if (!mol.getRingInfo()->isInitialized()) MolOps::symmetrizeSSSR(mol);
  const unsigned n = mol.getNumAtoms();
  array candidates;
  std::set<std::string> seen;
  const auto offer = [&](const std::string &name, const std::function<void(RWMol &)> &draw) {
    RWMol copy(mol);
    try {
      draw(copy);
      if (copy.getNumConformers() == 0 || !wedgeDrawing(copy)) return;
    } catch (const std::exception &) {
      return;
    }
    const Conformer &conformer = copy.getConformer();
    object positions;
    std::string print;
    for (const auto &[id, index] : built.ids) {
      const auto p = conformer.getAtomPos(index);
      if (!std::isfinite(p.x) || !std::isfinite(p.y)) return;
      positions[std::to_string(id)] = array{p.x, p.y};
      print += std::to_string(std::lround(p.x * 20)) + "," + std::to_string(std::lround(p.y * 20)) + ";";
    }
    if (!seen.insert(print).second) return;
    array wedges;
    std::map<unsigned, int> names;
    for (const auto &[id, index] : built.ids) names[index] = id;
    for (const Bond *bond : copy.bonds()) {
      if (!isWedge(bond)) continue;
      wedges.push_back(array{names[bond->getBeginAtomIdx()], names[bond->getEndAtomIdx()],
                             bond->getBondDir() == Bond::BEGINWEDGE ? "up" : "down"});
    }
    candidates.push_back(object{{"name", name}, {"positions", positions}, {"wedges", wedges}});
  };
  const auto standard = [](RWMol &m, bool templates, unsigned flips, unsigned samples, int seed) {
    RDDepict::Compute2DCoordParameters options;
    options.canonOrient = true;
    options.useRingTemplates = templates;
    options.nFlipsPerSample = flips;
    options.nSamples = samples;
    options.sampleSeed = seed;
    options.permuteDeg4Nodes = samples > 0;
    RDDepict::compute2DCoords(m, options);
  };
  offer("habitual", [&](RWMol &m) { standard(m, false, 0, 0, 0); });
  offer("anillos conocidos", [&](RWMol &m) { standard(m, true, 0, 0, 0); });
  if (n <= 400) offer("CoordGen", [&](RWMol &m) { CoordGen::addCoords(m); });
  // Conserva la disposición del dibujo: imita sus distancias entre átomos.
  if (n >= 4 && n <= 250 && mol.getNumConformers()) {
    double sum = 0;
    const Conformer &now = mol.getConformer();
    for (const Bond *b : mol.bonds())
      sum += (now.getAtomPos(b->getBeginAtomIdx()) - now.getAtomPos(b->getEndAtomIdx())).length();
    const double scale = sum > 1e-6 ? 1.5 * mol.getNumBonds() / sum : 1.0;
    RDDepict::DOUBLE_SMART_PTR distances(new double[n * (n - 1) / 2]);
    for (unsigned i = 1; i < n; ++i)
      for (unsigned j = 0; j < i; ++j)
        distances[i * (i - 1) / 2 + j] = scale * (now.getAtomPos(i) - now.getAtomPos(j)).length();
    const unsigned samples = n <= 60 ? 100 : 30;
    for (const bool permute : {false, true}) {
      offer(permute ? "parecida con giros" : "parecida", [&](RWMol &m) {
        RDDepict::compute2DCoordsMimicDistMat(m, &distances, false, true, 0.9, 3, samples, 25, permute, true);
      });
    }
  }
  if (n <= 150) {
    for (int seed = 1; seed <= 4; ++seed) {
      const std::string name = "variante " + std::to_string(seed);
      offer(name, [&](RWMol &m) { standard(m, true, 2, n <= 60 ? 40 : 15, seed); });
    }
  }
  return {{"ok", true}, {"candidates", candidates}, {"metadata", {{"method", method}}}};
}

std::string bondId(const Bond *b) {
  const std::string id = prop(b, "_ChemusonBondId");
  return id.empty() ? std::to_string(b->getIdx()) : id;
}

object targetsOf(const Targets &atoms, const Targets &bonds) {
  return {{"atoms", value_from(atoms)}, {"bonds", value_from(bonds)}};
}

/// Comprueba que toda cuña y todo descriptor documentado sean realizables.
Targets documentedCenters(RWMol &mol, const IdMap &ids) {
  std::set<unsigned> narrow;
  for (const Bond *b : mol.bonds()) {
    if (b->hasProp("_ChemusonAmbiguousStereo"))
      throw Failure("unsupported_stereochemistry:ambiguous_bond:" + bondId(b));
    if (isWedge(b)) narrow.insert(b->getBeginAtomIdx());
  }
  try {
    assignCip(mol, true);
  } catch (const std::exception &e) {
    throw Failure(std::string("unsupported_stereochemistry:wedge_assignment:") + e.what());
  }
  for (unsigned index : narrow) {
    // El extremo ancho puede ser otro estereocentro; esta cuña no lo define.
    const Atom *center = mol.getAtomWithIdx(index);
    const std::string saved = prop(center, "_ChemusonStereoCIP"), code = prop(center, "_CIPCode");
    if (saved.empty() && center->getChiralTag() == Atom::CHI_UNSPECIFIED)
      throw Failure("unsupported_stereochemistry:wedge_center_unresolved");
    const std::string label = code.empty() ? saved : code;
    if (label != "R" && label != "S")
      throw Failure("unsupported_stereochemistry:wedge_cip_unavailable:" + std::to_string(index));
  }
  Targets expected;
  for (const auto &[id, index] : ids) {
    Atom *atom = mol.getAtomWithIdx(index);
    const std::string name = std::to_string(id), requested = upper(prop(atom, "_ChemusonStereoCIP"));
    if (!requested.empty()) {
      if (requested != "R" && requested != "S")
        throw Failure("unsupported_stereochemistry:cip:" + name + ":" + requested);
      if (!narrow.count(index) && atom->getChiralTag() == Atom::CHI_UNSPECIFIED &&
          !selectSavedCip(mol, index, requested))
        throw Failure("unsupported_stereochemistry:unresolvable_cip:" + name + ":" + requested);
      const std::string observed = prop(mol.getAtomWithIdx(index), "_CIPCode");
      if (observed != requested)
        throw Failure("stereochemistry_conflict:atom:" + name + ":" + requested + ":" +
                      (observed.empty() ? "unknown" : observed));
      expected[name] = requested;
    } else if (narrow.count(index)) {
      const std::string observed = prop(atom, "_CIPCode");
      if (atom->getChiralTag() == Atom::CHI_UNSPECIFIED)
        throw Failure("unsupported_stereochemistry:wedge_unresolved:" + name);
      if (observed != "R" && observed != "S")
        throw Failure("unsupported_stereochemistry:wedge_cip_unavailable:" + name);
      expected[name] = observed;
    }
  }
  return expected;
}

Targets documentedDoubleBonds(const ROMol &mol) {
  Targets expected;
  const Labels labels = doubleBondLabels(mol);
  for (const Bond *b : mol.bonds()) {
    if (b->hasProp("_ChemusonAmbiguousStereo"))
      throw Failure("unsupported_stereochemistry:ambiguous_bond:" + bondId(b));
    const std::string target = upper(prop(b, "_ChemusonStereoEZ")), id = prop(b, "_ChemusonBondId");
    if (!b->hasProp("_ChemusonStereoEZ")) continue;
    if ((target != "E" && target != "Z") || id.empty())
      throw Failure("unsupported_stereochemistry:invalid_double_bond_label:" + bondId(b));
    if (b->getBondType() != Bond::DOUBLE)
      throw Failure("unsupported_stereochemistry:ez_on_non_double_bond:" + id);
    const auto label = labels.find(b->getIdx());
    // Sin etiqueta, lo guardado no corresponde a un doble enlace con E/Z.
    if (label == labels.end()) continue;
    if (label->second != target)
      throw Failure("unsupported_stereochemistry:ez_assignment:" + id + ":" + label->second);
    expected[id] = target;
  }
  return expected;
}

/// Centros de tres vecinos cuyo par libre RDKit no puede etiquetar desde 3D.
std::string cipFromThreeNeighbors(const ROMol &mol, unsigned index) {
  const Atom *atom = mol.getAtomWithIdx(index);
  if (!isTetrahedral(atom) || atom->getDegree() != 3 || mol.getNumConformers() == 0) return "";
  const Conformer &conf = mol.getConformer();
  std::vector<RDGeom::Point3D> v;
  for (const Atom *n : mol.atomNeighbors(atom)) v.push_back(conf.getAtomPos(n->getIdx()) - conf.getAtomPos(index));
  const double volume = v[0].dotProduct(v[1].crossProduct(v[2]));
  if (std::abs(volume) <= 1e-12) return "";
  const double sign = atom->getChiralTag() == Atom::CHI_TETRAHEDRAL_CW ? -1.0 : 1.0;
  RWMol candidate(mol);
  if (volume * sign < 0) candidate.getAtomWithIdx(index)->invertChirality();
  assignCip(candidate);
  return cipOf(candidate.getAtomWithIdx(index));
}

/// Rechaza geometrías que invierten un R/S o E/Z documentado. Vacío si es buena.
std::string checkStereo(const ROMol &mol, const Built &built, const Targets &atoms, const Targets &bonds) {
  if (atoms.empty() && bonds.empty()) return "";
  RWMol observed(mol);
  try {
    MolOps::assignStereochemistryFrom3D(observed, -1, true);
    assignCip(observed);
  } catch (const std::exception &e) {
    return std::string("stereochemistry_unverifiable:") + e.what();
  }
  for (const auto &[id, target] : atoms) {
    const unsigned index = built.byId.at(std::stoi(id));
    std::string actual = prop(observed.getAtomWithIdx(index), "_CIPCode");
    if (actual.empty()) actual = cipFromThreeNeighbors(mol, index);
    if (actual != target)
      return "stereochemistry_inversion:atom:" + id + ":" + target + ":" + (actual.empty() ? "unknown" : actual);
  }
  if (bonds.empty()) return "";
  const Conformer &conf = mol.getConformer();
  for (const Bond *b : mol.bonds()) {
    const std::string id = prop(b, "_ChemusonBondId");
    const auto target = bonds.find(id);
    if (id.empty() || target == bonds.end()) continue;
    const auto &references = b->getStereoAtoms();
    const std::string unverifiable = "stereochemistry_unverifiable:bond:" + id;
    if (references.size() != 2) return unverifiable;
    const auto begin = conf.getAtomPos(b->getBeginAtomIdx()), end = conf.getAtomPos(b->getEndAtomIdx());
    const auto axis = end - begin;
    if (axis.lengthSq() <= 1e-12) return unverifiable;
    const auto project = [&](RDGeom::Point3D v) { return v - axis * (v.dotProduct(axis) / axis.lengthSq()); };
    const auto first = project(conf.getAtomPos(references[0]) - begin);
    const auto second = project(conf.getAtomPos(references[1]) - end);
    const double dot = first.dotProduct(second), size = std::sqrt(first.lengthSq() * second.lengthSq());
    if (size <= 1e-12 || std::abs(dot) <= size * 1e-6) return unverifiable;
    const bool cis = b->getStereo() == Bond::STEREOZ || b->getStereo() == Bond::STEREOCIS;
    if ((dot > 0) != cis)
      return "stereochemistry_inversion:bond:" + id + ":" + target->second + ":" + (target->second == "Z" ? "E" : "Z");
  }
  return "";
}

std::string checkGeometry(const ROMol &mol) {
  if (mol.getNumConformers() == 0) return "missing_conformer";
  const Conformer &conf = mol.getConformer();
  for (unsigned i = 0; i < mol.getNumAtoms(); ++i) {
    const auto p = conf.getAtomPos(i);
    if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
      return "non_finite_coordinate:" + std::to_string(i);
  }
  for (const Bond *b : mol.bonds()) {
    if (b->getBondType() == Bond::DATIVE) continue;
    const double d = (conf.getAtomPos(b->getBeginAtomIdx()) - conf.getAtomPos(b->getEndAtomIdx())).length();
    if (d < 0.2 || d > 4.0) return "bond_length_out_of_range:" + std::to_string(b->getIdx()) + ":" + std::to_string(d);
  }
  return "";
}

object positionsOf(const ROMol &mol, const IdMap &ids) {
  object positions;
  const Conformer &conf = mol.getConformer();
  for (const auto &[id, index] : ids) {
    const auto p = conf.getAtomPos(index);
    positions[std::to_string(id)] = array{p.x, p.y, p.z};
  }
  return positions;
}

/// Hidrógenos añadidos por RDKit que no están en el documento.
void addGenerated(object &out, const ROMol &mol, const IdMap &ids) {
  std::map<unsigned, value> names;
  for (const auto &[id, index] : ids) names[index] = id;
  array atoms, bonds;
  const Conformer &conf = mol.getConformer();
  for (const Atom *a : mol.atoms()) {
    if (a->getIdx() < ids.size() || a->getAtomicNum() != 1) continue;
    const std::string name = "genH" + std::to_string(a->getIdx());
    names[a->getIdx()] = value(name);
    const auto p = conf.getAtomPos(a->getIdx());
    atoms.push_back(object{{"id", name}, {"element", "H"}, {"coords", array{p.x, p.y, p.z}}});
  }
  for (const Bond *b : mol.bonds()) {
    const unsigned first = b->getBeginAtomIdx(), second = b->getEndAtomIdx();
    if ((first < ids.size() && second < ids.size()) || !names.count(first) || !names.count(second)) continue;
    bonds.push_back(object{{"id", "genB" + std::to_string(b->getIdx())},
                           {"a1_id", names[first]},
                           {"a2_id", names[second]},
                           {"order", std::max(1, static_cast<int>(std::lround(b->getBondTypeAsDouble())))}});
  }
  out["generated_atoms"] = atoms;
  out["generated_bonds"] = bonds;
}

struct Field {
  std::unique_ptr<ForceFields::ForceField> field;
  std::string method;
};

/// Sin campo si faltan parámetros para algún átomo.
Field forceField(ROMol &mol, const std::string &requested) {
  Field result;
  if (requested == "UFF") {
    result.method = "UFF";
    result.field.reset(UFF::constructForceField(mol, 10.0, -1, true));
  } else {
    result.method = requested == "MMFF94S" ? "MMFF94s" : "MMFF94";
    // MMFF cambia la aromaticidad de la molécula aunque le falten parámetros, y
    // el campo que se pruebe después la necesita intacta.
    ROMol probe(mol);
    if (!MMFF::MMFFMolProperties(probe).isValid()) return result;
    MMFF::MMFFMolProperties properties(mol, result.method);
    if (!properties.isValid()) return result;
    result.field.reset(MMFF::constructForceField(mol, &properties, 100.0, -1, true));
  }
  if (result.field) result.field->initialize();
  return result;
}

std::string requestedField(const object &request) {
  const std::string name = upper(text(request, "forcefield"));
  return name.empty() ? "MMFF94" : name;
}

object conformer3d(const object &request, const Emit &emit) {
  const auto started = std::chrono::steady_clock::now();
  const auto stage = [&](const char *name, const char *message) {
    emit({{"event", "progress"}, {"stage", name}, {"message", message}});
  };
  const auto unsupported = [](const std::exception &e) { return failure("unsupported_stereochemistry", e.what()); };
  stage("payload_received", "Preparando la molécula.");
  Built built = build(request);
  if (!built.mol) return failure("invalid_graph", built.error);
  RWMol &mol = *built.mol;
  if (mol.getNumAtoms() == 0) return failure("invalid_graph", "empty_graph");
  stage("sanitization", "Comprobando valencias.");
  try {
    MolOps::sanitizeMol(mol);
  } catch (const std::exception &e) {
    return failure("invalid_graph", std::string("sanitize_failed:") + e.what());
  }
  size_t largest = 0;
  for (const auto &ring : mol.getRingInfo()->atomRings()) largest = std::max(largest, ring.size());
  const bool macrocycle = largest >= 8;
  stage("hydrogen_stereo", "Añadiendo hidrógenos y comprobando la estereoquímica.");
  Targets atoms, bonds;
  try {
    atoms = documentedCenters(mol, built.ids);
  } catch (const std::exception &e) {
    return unsupported(e);
  }
  RWMol full(mol);
  try {
    MolOps::addHs(full, false, true);
  } catch (const std::exception &e) {
    return failure("invalid_graph", std::string("hydrogen_addition_failed:") + e.what());
  }
  try {
    bonds = documentedDoubleBonds(full);
  } catch (const std::exception &e) {
    return unsupported(e);
  }
  assignCip(full);
  stage("embedding", "Buscando una geometría.");
  const long long seedText = integer(request, "seed", 0xC0FFEE);
  const long long base = std::llabs(seedText ? seedText : 0xC0FFEE) % 2147483646LL + 1;
  array attempts;
  bool embedded = false;
  constexpr int LIMIT = 4;
  for (int i = 0; i < LIMIT && !embedded; ++i) {
    auto params = DGeomHelpers::ETKDGv3;
    params.randomSeed = static_cast<int>((base + i * 104729LL - 1) % 2147483646LL + 1);
    params.useRandomCoords = i == LIMIT - 1;
    params.numThreads = 1;
    params.maxIterations = 100;
    if (macrocycle) params.useMacrocycleTorsions = params.useMacrocycle14config = true;
    int code = -1;
    try {
      code = DGeomHelpers::EmbedMolecule(full, params);
    } catch (const std::exception &) {
    }
    attempts.push_back(object{{"seed", params.randomSeed}, {"return_code", code}});
    embedded = code == 0;
  }
  if (!embedded) return failure("embed_failed", "ETKDG agotó 4 intentos");
  if (const auto error = checkStereo(full, built, atoms, bonds); !error.empty())
    return failure("unsupported_stereochemistry", error);
  if (const auto error = checkGeometry(full); !error.empty()) return failure("geometry_invalid", error);
  const RWMol raw(full);
  stage("minimization", "Minimizando la energía.");
  const std::string requested = requestedField(request);
  const std::string second = requested == "MMFF94S" || requested == "MMFF94" ? "UFF" : "MMFF94";
  const std::string first = requested == "MMFF94S" || requested == "UFF" ? requested : "MMFF94";
  Field chosen;
  std::string detail, problem = "missing_forcefield_parameters";
  for (const std::string &name : {first, first == "MMFF94" ? std::string("UFF") : second}) {
    try {
      chosen = forceField(full, name);
      if (chosen.field) break;
      detail = name == "UFF" ? "forcefield_unavailable" : "missing_mmff_parameters";
    } catch (const std::exception &e) {
      chosen.field.reset();
      detail = std::string("forcefield_setup_failed:") + e.what();
    }
  }
  value energy;
  std::string method = "unoptimized";
  if (chosen.field) {
    problem.clear();
    try {
      const int code = chosen.field->minimize(std::max(1, integer(request, "max_iters", 200)), 1e-4, 1e-6);
      const double reached = chosen.field->calcEnergy();
      if (code != 0) {
        problem = detail = "minimization_not_converged";
      } else if (!std::isfinite(reached)) {
        problem = detail = "minimization_invalid_energy";
      } else {
        std::string error = checkStereo(full, built, atoms, bonds);
        if (error.empty()) error = checkGeometry(full);
        if (error.empty()) {
          energy = reached;
          method = lower(chosen.method);
        } else {
          problem = "minimization_geometry_invalid";
          detail = "minimized_geometry_invalid:" + error;
        }
      }
    } catch (const std::exception &e) {
      problem = "minimization_failed";
      detail = std::string("minimization_failed:") + e.what();
    }
  }
  chosen.field.reset();
  const ROMol &final = problem.empty() ? full : raw;
  const bool converged = !energy.is_null();
  stage("publication", "Modelo listo.");
  const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - started;
  object metadata{{"source", "rdkit"},
                  {"method", method},
                  {"energy", energy},
                  {"energy_unit", converged ? value("kcal/mol") : value()},
                  {"converged", converged},
                  {"stereochemistry", targetsOf(atoms, bonds)},
                  {"macrocycle_used", macrocycle},
                  {"attempts", attempts},
                  {"elapsed_s", elapsed.count()}};
  addGenerated(metadata, final, built.ids);
  return {{"ok", true},
          {"positions", positionsOf(final, built.ids)},
          {"metadata", metadata},
          {"message", problem.empty() ? "" : problem + ": " + detail}};
}

/// Coordenadas de partida de todos los átomos, o nada.
bool startFrom(RWMol &mol, const Built &built, const object &request) {
  const value *raw = get(request, "coordinates");
  if (!raw || !raw->is_object() || raw->as_object().empty()) return false;
  auto conf = std::make_unique<Conformer>(mol.getNumAtoms());
  for (const auto &[id, index] : built.ids) {
    const value *point = raw->as_object().if_contains(std::to_string(id));
    if (!point || !point->is_array() || point->as_array().size() != 3) return false;
    const array &p = point->as_array();
    conf->setAtomPos(index, {p[0].to_number<double>(), p[1].to_number<double>(), p[2].to_number<double>()});
  }
  mol.clearConformers();
  mol.addConformer(conf.release(), true);
  return true;
}

object optimize3d(const object &request, const Emit &emit) {
  const Built built = require(request);
  RWMol &mol = *built.mol;
  if (mol.getNumAtoms() == 0) return failure("empty_graph");
  const std::string requested = requestedField(request);
  const int limit = std::max(1, integer(request, "max_iters", 200));
  const int step = std::max(1, integer(request, "steps_per_update", limit));
  const int seedText = integer(request, "seed", 0xC0FFEE), seed = seedText ? seedText : 0xC0FFEE;
  try {
    MolOps::sanitizeMol(mol);
    const Targets atoms = documentedCenters(mol, built.ids);
    const bool resumed = startFrom(mol, built, request);
    RWMol full(mol);
    MolOps::addHs(full, false, true);
    const Targets bonds = documentedDoubleBonds(full);
    if (!resumed) {
      auto params = DGeomHelpers::ETKDGv3;
      params.randomSeed = seed;
      params.useRandomCoords = true;
      const int code = DGeomHelpers::EmbedMolecule(full, params);
      if (code != 0) return failure("embed_failed", std::to_string(code));
    }
    if (const auto error = checkStereo(full, built, atoms, bonds); !error.empty()) return failure(error);
    if (requested != "UFF" && requested != "MMFF94" && requested != "MMFF94S")
      return failure("unsupported_forcefield", requested);
    Field chosen = forceField(full, requested);
    if (!chosen.field) return failure(requested == "UFF" ? "forcefield_unavailable" : "missing_mmff_parameters");
    std::set<int> fixed;
    for (const value &item : list(request, "fixed_atom_ids")) {
      if (!item.is_number()) continue;
      const int id = static_cast<int>(item.to_number<double>());
      if (const auto index = built.index(id); index && fixed.insert(id).second)
        chosen.field->fixedPoints().push_back(static_cast<int>(*index));
    }
    int code = 1, done = 0;
    object last;
    while (done < limit) {
      const int block = std::min(step, limit - done);
      code = chosen.field->minimize(block, 1e-4, 1e-6);
      done += block;
      if (const auto error = checkStereo(full, built, atoms, bonds); !error.empty()) return failure(error);
      last = {{"event", "frame"},
              {"step", done},
              {"energy", chosen.field->calcEnergy()},
              {"energy_unit", "kcal/mol"},
              {"forcefield", chosen.method},
              {"max_iters", limit},
              {"fixed_atom_ids", value_from(fixed)},
              {"converged", code == 0},
              {"positions", positionsOf(full, built.ids)},
              {"stereochemistry", targetsOf(atoms, bonds)}};
      addGenerated(last, full, built.ids);
      emit(last);
      if (code == 0) break;
    }
    last.erase("event");
    object positions = last.at("positions").as_object();
    last.erase("positions");
    last["source"] = "rdkit";
    last["method"] = chosen.method;
    last["used_initial_coordinates"] = resumed;
    return {{"ok", true}, {"positions", positions}, {"metadata", last}};
  } catch (const Failure &e) {
    return failure(e.what());
  } catch (const std::exception &e) {
    return failure("optimize3d_failed", e.what());
  }
}

// --- Descriptores para nombres -----------------------------------------------------

std::string axialLabel(const std::string &raw) {
  std::string s = lower(raw);
  std::erase_if(s, [](char c) { return c == '-' || c == '_'; });
  if (s == "ra" || s == "r") return "R_a";
  if (s == "sa" || s == "s") return "S_a";
  return "";
}

object chainDescriptors(const object &request, bool advanced) {
  const Built built = require(request);
  const array &chain = list(request, "chain");
  if (chain.empty()) return failure("missing_chain");
  std::map<int, int> locants;
  std::map<unsigned, int> atomOf;
  for (size_t i = 0; i < chain.size(); ++i)
    locants[static_cast<int>(chain[i].to_number<double>())] = static_cast<int>(i) + 1;
  for (const auto &[id, index] : built.ids) atomOf[index] = id;
  try {
    RWMol &mol = *built.mol;
    std::vector<std::pair<int, std::string>> found;
    assignCip(mol);
    for (const auto &[index, label] : chiralCenters(mol)) {
      const auto it = locants.find(atomOf[index]);
      if (it != locants.end() && (label == "R" || label == "S"))
        found.emplace_back(it->second, std::to_string(it->second) + label);
    }
    for (const auto &[index, label] : doubleBondLabels(mol)) {
      const Bond *b = mol.getBondWithIdx(index);
      const auto first = locants.find(atomOf[b->getBeginAtomIdx()]), second = locants.find(atomOf[b->getEndAtomIdx()]);
      if (first == locants.end() || second == locants.end()) continue;
      const int locant = std::min(first->second, second->second);
      found.emplace_back(locant, std::to_string(locant) + label);
    }
    std::sort(found.begin(), found.end());
    std::vector<std::string> names;
    const auto add = [&](const std::string &name) {
      if (!name.empty() && std::find(names.begin(), names.end(), name) == names.end()) names.push_back(name);
    };
    for (const auto &item : found) advanced ? add(item.second) : names.push_back(item.second);
    if (advanced) {
      const auto extra = [&](const object &data, int locant, const char *face, std::set<std::string> faces, bool first) {
        const std::string helix = upper(text(data, "stereo_helical")), n = std::to_string(locant);
        const std::string axial = axialLabel(text(data, "stereo_axial")), side = lower(text(data, face));
        const std::string turn = helix == "M" || helix == "P" ? helix : "";
        if (first) add(turn);
        if (!axial.empty()) add(n + axial);
        if (faces.count(side)) add(n + side);
        if (!first) add(turn);
      };
      for (const value &item : list(request, "atoms")) {
        const object &data = item.as_object();
        const auto it = locants.find(integer(data, "id"));
        if (it != locants.end()) extra(data, it->second, "stereo_si_re", {"si", "re"}, true);
      }
      for (const value &item : list(request, "bonds")) {
        const object &data = item.as_object();
        const auto first = locants.find(integer(data, "a1_id")), second = locants.find(integer(data, "a2_id"));
        if (first != locants.end() && second != locants.end())
          extra(data, std::min(first->second, second->second), "stereo_endo_exo", {"endo", "exo"}, false);
      }
    }
    return {{"ok", true}, {"descriptors", value_from(names)}};
  } catch (const std::exception &e) {
    return failure("stereo_failed", e.what());
  }
}

// --- Archivos ChemDraw ------------------------------------------------------------

object chemdraw(const object &request) {
  const std::string encoded = text(request, "value");
  const bool binary = lower(text(request, "format")) == "cdx";
  std::string data;
  if (binary) {
    const auto nibble = [](char c) { return std::isdigit(static_cast<unsigned char>(c)) ? c - '0' : (c | 32) - 'a' + 10; };
    for (size_t i = 0; i + 1 < encoded.size(); i += 2)
      data.push_back(static_cast<char>(nibble(encoded[i]) << 4 | nibble(encoded[i + 1])));
  } else {
    data = encoded;
  }
  v2::ChemDrawParserParams params;
  params.sanitize = false;
  params.removeHs = false;
  params.format = binary ? v2::CDXFormat::CDX : v2::CDXFormat::CDXML;
  std::istringstream stream(data);
  array blocks;
  for (auto &mol : v2::MolsFromChemDrawDataStream(stream, params)) {
    if (!mol) continue;
    mol->updatePropertyCache(false);
    blocks.push_back(value(MolToMolBlock(*mol, true, -1, false)));
  }
  return {{"ok", true}, {"molblocks", blocks}};
}

object answer(const object &request, const Emit &emit) {
  const std::string mode = get(request, "mode") ? text(request, "mode") : "graph";
  if (mode == "diagnostics") return {{"ok", true}, {"rdkit", rdkitVersion}, {"inchi", getInchiVersion()}};
  if (mode == "text") return textMode(request);
  if (mode == "to_molblock") return toMolblock(request);
  if (mode == "smiles_depict_candidates") return depictCandidates(request);
  if (mode == "graph_to_molblock") return graphToMolblock(request);
  if (mode == "graph_stereo_extract") return stereoExtract(request);
  if (mode == "graph_to_smiles") return graphToSmiles(request);
  if (mode == "validate_smiles") return validateSmiles(request);
  if (mode == "graph_to_inchi") return graphToInchi(request);
  if (mode == "cml_stereo") return cmlStereo(request);
  if (mode == "cml_stereo_read") return cmlStereoRead(request);
  if (mode == "compare_stereo") return compareStereo(request);
  if (mode == "graph_descriptors") return graphDescriptors(request);
  if (mode == "graph_summary") return graphSummary(request);
  if (mode == "graph_conformer3d") return conformer3d(request, emit);
  if (mode == "graph_optimize3d") return optimize3d(request, emit);
  if (mode == "graph_clean2d") return clean2d(request);
  if (mode == "graph_redraw") return redraw(request);
  if (mode == "chemdraw") return chemdraw(request);
  if (mode == "graph" || mode == "advanced_graph") return chainDescriptors(request, mode != "graph");
  return failure("unknown_mode");
}

char *duplicate(const std::string &s) {
  char *copy = static_cast<char *>(std::malloc(s.size() + 1));
  if (copy) std::memcpy(copy, s.c_str(), s.size() + 1);
  return copy;
}

}  // namespace

extern "C" {

using ChemusonEvent = void (*)(void *context, const char *text, size_t length);

/// Atiende una petición. Devuelve texto que se libera con `chemuson_rdkit_free`,
/// o nulo si no hay memoria.
char *chemuson_rdkit_request(const char *data, size_t length, ChemusonEvent event, void *context) noexcept {
  static const bool quiet = [] {
    boost::logging::disable_logs("rdApp.*");
    return true;
  }();
  (void)quiet;
  try {
    object result;
    try {
      const value request = json::parse(json::string_view(data, length));
      result = request.is_object() ? answer(request.as_object(),
                                            [&](const object &o) {
                                              const std::string s = json::serialize(o);
                                              if (event) event(context, s.data(), s.size());
                                            })
                                   : failure("invalid_request");
    } catch (const Failure &e) {
      result = failure(e.what());
    } catch (const std::exception &e) {
      result = failure("failed", e.what());
    } catch (...) {
      result = failure("failed");
    }
    return duplicate(json::serialize(result));
  } catch (...) {
    return nullptr;
  }
}

void chemuson_rdkit_free(char *text) noexcept { std::free(text); }
}
