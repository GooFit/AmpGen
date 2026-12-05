#if USE_ROOT
#include <Rtypes.h>
#include <TDirectory.h>
#include <TEventList.h>
#include <TH1.h>
#include <TH2.h>
#include <TTree.h>
#include <TFile.h>
#include <TROOT.h>
#endif

#include <stddef.h>
#include <cstdint>
#include <complex>
#include <fstream>
#include <functional>
#include <iterator>
#include <map>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include "AmpGen/ArgumentPack.h"
#include "AmpGen/CompiledExpressionBase.h"
#include "AmpGen/EventList.h"
#include "AmpGen/EventType.h"
#include "AmpGen/MsgService.h"
#include "AmpGen/Projection.h"
#include "AmpGen/TreeReader.h"
#include "AmpGen/Utilities.h"
#include "AmpGen/Event.h"
#include "AmpGen/Types.h"
#include "AmpGen/ProfileClock.h"
using namespace AmpGen;

EventList::EventList(const EventType &type) : m_eventType(type) {}

#if USE_ROOT
void EventList::loadFromFile(const std::string &fname, const ArgumentPack &args) {
  auto current_file = gFile;
  auto tokens = split(fname, ':');
  TTree *tree = nullptr;
  if(fname == "") FATAL("Filename must be specified to load data");
  if(tokens.size() == 2) {
    gFile = TFile::Open(tokens[0].c_str(), "READ");
    if(gFile == nullptr) FATAL("Failed to load file: " << tokens[0]);
    tree = (TTree *)gFile->Get(tokens[1].c_str());
  } else {
    gFile = TFile::Open(fname.c_str(), "READ");
    if(gFile == nullptr) FATAL("Failed to load file: " << tokens[0]);
    tree = (TTree *)gFile->Get("DalitzEventList");
  }
  if(tree == nullptr) FATAL("Failed to load tree from file: " << fname);
  loadFromTree(tree, args);
  gFile->Close();
  gFile = current_file;
}
#else
// Simple binary event dump, used when built without ROOT:
//   magic "AMPGBIN1" | uint32 eventSize | uint8 isTD | uint32 len + eventType string
//   | uint64 nEvents | uint32 nExtensions + (uint32 len + name + uint32 pos) per extension
//   | per event: eventSize doubles + weight + genPdf
void EventList::loadFromFile(const std::string &fname, const ArgumentPack &args) {
  if(fname == "") FATAL("Filename must be specified to load data");
  std::ifstream in(fname, std::ios::binary);
  if(!in.good()) FATAL("Failed to load file: " << fname);
  char magic[8];
  in.read(magic, 8);
  if(!in.good() || std::string(magic, 8) != "AMPGBIN1") FATAL("File: " << fname << " is not an AmpGen binary event file");
  uint32_t eventSize = 0;
  uint8_t isTD = 0;
  in.read(reinterpret_cast<char *>(&eventSize), sizeof(eventSize));
  in.read(reinterpret_cast<char *>(&isTD), sizeof(isTD));
  uint32_t strLen = 0;
  in.read(reinterpret_cast<char *>(&strLen), sizeof(strLen));
  std::string typeString(strLen, '\0');
  in.read(&typeString[0], strLen);
  uint64_t nEvents = 0;
  in.read(reinterpret_cast<char *>(&nEvents), sizeof(nEvents));
  uint32_t nExtensions = 0;
  in.read(reinterpret_cast<char *>(&nExtensions), sizeof(nExtensions));
  m_extensions.clear();
  for(uint32_t e = 0; e != nExtensions; ++e) {
    uint32_t nameLen = 0;
    in.read(reinterpret_cast<char *>(&nameLen), sizeof(nameLen));
    std::string name(nameLen, '\0');
    in.read(&name[0], nameLen);
    uint32_t pos = 0;
    in.read(reinterpret_cast<char *>(&pos), sizeof(pos));
    m_extensions[name] = pos;
  }
  if(!in.good()) FATAL("Failed to read header of file: " << fname);
  if(m_eventType.size() == 0) {
    m_eventType = EventType(split(typeString, ' '), isTD);
    INFO("Attempted automatic deduction of eventType: " << m_eventType);
  }
  if(args.getArg<Filter>(std::string("")).val != "" || args.getArg<EntryList>(std::vector<size_t>({})).val.size() != 0)
    WARNING("Filter/EntryList selections are not supported for binary event files, ignoring");
  reserve(nEvents);
  for(uint64_t i = 0; i != nEvents; ++i) {
    Event evt(eventSize);
    in.read(reinterpret_cast<char *>(evt.address(0)), eventSize * sizeof(real_t));
    real_t weight = 1, genPdf = 1;
    in.read(reinterpret_cast<char *>(&weight), sizeof(real_t));
    in.read(reinterpret_cast<char *>(&genPdf), sizeof(real_t));
    if(!in.good()) FATAL("Failed to read event " << i << " from file: " << fname);
    evt.setWeight(weight);
    evt.setGenPdf(genPdf);
    push_back(evt);
  }
  INFO("Loaded " << size() << " events from binary file " << fname);
}
#endif

void EventList::saveToFile(const std::string &fname) const {
  std::ofstream out(fname, std::ios::binary | std::ios::trunc);
  if(!out.good()) FATAL("Failed to open file for writing: " << fname);
  const char magic[8] = {'A', 'M', 'P', 'G', 'B', 'I', 'N', '1'};
  out.write(magic, 8);
  uint32_t eventSize = size() == 0 ? m_eventType.eventSize() : m_data[0].size();
  uint8_t isTD = m_eventType.isTimeDependent();
  std::string typeString = m_eventType.constructor_string();
  uint32_t strLen = typeString.size();
  uint64_t nEvents = size();
  uint32_t nExtensions = m_extensions.size();
  out.write(reinterpret_cast<const char *>(&eventSize), sizeof(eventSize));
  out.write(reinterpret_cast<const char *>(&isTD), sizeof(isTD));
  out.write(reinterpret_cast<const char *>(&strLen), sizeof(strLen));
  out.write(typeString.data(), strLen);
  out.write(reinterpret_cast<const char *>(&nEvents), sizeof(nEvents));
  out.write(reinterpret_cast<const char *>(&nExtensions), sizeof(nExtensions));
  for(const auto &[name, pos] : m_extensions) {
    uint32_t nameLen = name.size();
    out.write(reinterpret_cast<const char *>(&nameLen), sizeof(nameLen));
    out.write(name.data(), nameLen);
    out.write(reinterpret_cast<const char *>(&pos), sizeof(pos));
  }
  for(const auto &evt : m_data) {
    out.write(reinterpret_cast<const char *>(evt.address(0)), eventSize * sizeof(real_t));
    real_t weight = evt.weight();
    real_t genPdf = evt.genPdf();
    out.write(reinterpret_cast<const char *>(&weight), sizeof(real_t));
    out.write(reinterpret_cast<const char *>(&genPdf), sizeof(real_t));
  }
  if(!out.good()) FATAL("Failed to write to file: " << fname);
  INFO("Wrote " << size() << " events to binary file " << fname);
}

template <typename key_type, typename value_type, typename default_type = key_type>
key_type inv_map(const std::map<key_type, value_type> &mp, const value_type &k, const default_type &df = default_type()) {
  for(const auto &[key, val] : mp)
    if(val == k) return key;
  return df;
}

#if USE_ROOT
void EventList::loadFromTree(TTree *tree, const ArgumentPack &args) {
  ProfileClock read_time;
  if(m_eventType.size() == 0) {
    auto tokens = split(tree->GetTitle(), ' ');
    bool is_TD = false;
    for(auto br : *tree->GetListOfBranches()) {
      if(std::string(br->GetName()).find("_decayTime") != std::string::npos) is_TD = true;
    }
    if(tokens.size() != 1) m_eventType = EventType(tokens, is_TD);
    INFO("Attempted automatic deduction of eventType: " << m_eventType);
  }
  auto filter = args.getArg<Filter>(std::string("")).val;
  auto getGenPdf = args.getArg<GetGenPdf>(true).val;
  auto weightBranch = args.getArg<WeightBranch>(std::string("")).val;
  auto branches = args.getArg<Branches>().val;
  auto extraBranches = args.getArg<ExtraBranches>().val;
  auto applySym = args.getArg<ApplySym>(false).val;
  auto entryList = args.getArg<EntryList>().val;
  auto eventFormat = m_eventType.getEventFormat(true);
  auto inputUnits = args.getArg<InputUnits>(Units::GeV);
  auto idBranches = args.getArg<IdBranches>({}).val;
  Event temp(eventFormat.size() + extraBranches.size());
  temp.setWeight(1);
  temp.setGenPdf(1);
  tree->SetBranchStatus("*", 0);
  TreeReader tr(tree);
  bool hasEnergy = branches.size() == 0 || branches.size() == 4 * m_eventType.size(); // if the energy of the particle has been
                                                                                      // explicitly specified //
  std::vector<int> ids(m_eventType.size());
  if(branches.size() != 0) {
    DEBUG("Branches = [" << vectorToString(branches, ", ") << "]");
    for(unsigned p = 0; p != branches.size(); ++p) {
      auto pos = hasEnergy ? p : 4 * int(p / 3) + p % 3;
      DEBUG("Setting branch: " << branches[p] << " pos: " << pos << " fmt = " << inv_map(eventFormat, pos, "NOT FOUND") << " has energy? " << hasEnergy);
      tr.setBranch(branches[p], &(temp[pos]));
    }
    if(idBranches.size() != 0) {
      if(idBranches.size() != m_eventType.size())
        FATAL("Number of ID branches should be number of final state "
              "particles");
      for(int i = 0; i != ids.size(); ++i) tr.setBranch(idBranches[i], ids.data() + i);
    }
  } else
    for(auto &branch : eventFormat) tr.setBranch(branch.first, &(temp[branch.second]));
  auto pos = eventFormat.size();
  for(const auto &branch : extraBranches) {
    tr.setBranch(branch, &(temp[pos]));
    m_extensions[branch] = pos++;
  }
  if(getGenPdf) tr.setBranch("genPdf", temp.pGenPdf());
  if(weightBranch != "") tr.setBranch(weightBranch, temp.pWeight());
  if(filter != "") {
    if(entryList.size() != 0) {
      WARNING("Specified entry list and filter, will overwrite list with "
              "specified selection");
    }
    tr.prepare();
    tree->Draw(">>evtList", filter.c_str());
    TEventList *evtList = (TEventList *)gDirectory->Get("evtList");
    for(int i = 0; i < evtList->GetN(); ++i) entryList.push_back(evtList->GetEntry(i));
  }
  if(entryList.size() != 0) tr.setEntryList(entryList);
  m_data.reserve(tr.nEntries());
  auto symmetriser = m_eventType.symmetriser();
  auto automaticOrdering = m_eventType.automaticOrdering();
  for(const auto &evt : tr) {
    if(inputUnits != Units::GeV)
      for(unsigned k = 0; k != eventFormat.size(); ++k) temp[k] *= to_double(inputUnits);
    if(idBranches.size() != 0 && !automaticOrdering(temp, ids)) WARNING("Failed to order event: " << evt);
    if(applySym) symmetriser(temp);
    if(!hasEnergy) {
      for(unsigned int k = 0; k != m_eventType.size(); ++k)
        temp[4 * k + 3] = sqrt(m_eventType.mass(k) * m_eventType.mass(k) + temp[4 * k + 0] * temp[4 * k + 0] + temp[4 * k + 1] * temp[4 * k + 1]
                               + temp[4 * k + 2] * temp[4 * k + 2]);
    }
    push_back(temp);
  }
  read_time.stop();
  INFO("Time to read tree = " << read_time << "[ms]; nEntries = " << size());
}
#endif

#if USE_ROOT
TTree *EventList::tree(const std::string &name, const std::vector<std::string> &extraBranches) const {
  std::string title = m_eventType.mother();
  for(unsigned i = 0; i != m_eventType.size(); ++i) title += " " + m_eventType[i];
  TTree *outputTree = new TTree(name.c_str(), title.c_str());
  if(size() == 0) {
    ERROR("Trying to output empty tree");
    return nullptr;
  }
  Event tmp = *(begin());
  double genPdf = 1;
  double weight = 1;
  auto format = m_eventType.getEventFormat(true);
  for(const auto &f : format) outputTree->Branch(f.first.c_str(), tmp.address(f.second));
  for(const auto &f : m_extensions) outputTree->Branch(f.first.c_str(), tmp.address(f.second));
  outputTree->Branch("genPdf", &genPdf);
  outputTree->Branch("weight", &weight);
  for(const auto &evt : *this) {
    tmp = evt;
    genPdf = evt.genPdf();
    weight = evt.weight();
    outputTree->Fill();
  }
  return outputTree;
}
#endif

#if USE_ROOT
std::vector<TH1D *> EventList::makeProjections(const std::vector<Projection> &projections, const ArgumentPack &args) {
  std::vector<TH1D *> plots;
  for(const auto &proj : projections) plots.push_back(makeProjection(proj, args));
  return plots;
}

TH1D *EventList::makeProjection(const Projection &projection, const ArgumentPack &args) const {
  auto selection = args.getArg<PlotOptions::Selection>().val;
  auto weightFunction = args.getArg<WeightFunction>().val;
  std::string prefix = args.getArg<PlotOptions::Prefix>(std::string(""));
  auto plot = projection.plot(prefix);
  plot->SetLineColor(args.getArg<PlotOptions::LineColor>(kBlack).val);
  plot->SetMarkerSize(0);
  for(auto &evt : m_data) {
    if(selection != nullptr && !selection(evt)) continue;
    auto pos = projection(evt);
    plot->Fill(pos, evt.weight() * (weightFunction == nullptr ? 1 : weightFunction(evt) / evt.genPdf()));
  }
  if(selection != nullptr) INFO("Filter efficiency = " << plot->GetEntries() << " / " << size());
  return plot;
}

TH2D *EventList::makeProjection(const Projection2D &projection, const ArgumentPack &args) const {
  auto selection = args.getArg<PlotOptions::Selection>().val;
  auto weightFunction = args.getArg<WeightFunction>().val;
  std::string prefix = args.getArg<PlotOptions::Prefix>().val;
  auto plot = projection.plot(prefix);
  for(auto &evt : m_data) {
    if(selection != nullptr && !selection(evt)) continue;
    auto pos = projection(evt);
    plot->Fill(pos.first, pos.second, evt.weight() * (weightFunction == nullptr ? 1 : weightFunction(evt) / evt.genPdf()));
  }
  return plot;
}
#endif

double EventList::integral() const {
  return std::accumulate(std::begin(*this), std::end(*this), 0, [](double rv, const auto &evt) { return rv + evt.weight(); });
}

void EventList::add(const EventList &evts) {
  unsigned s0 = m_data.size();
  m_data.resize(s0 + evts.size());
  for(unsigned i = 0; i != evts.size(); ++i) {
    m_data[s0 + i] = evts[i];
    m_data[s0 + i].setIndex(s0 + i);
  }
}

void EventList::clear() { m_data.clear(); }

void EventList::erase(const std::vector<Event>::iterator &begin, const std::vector<Event>::iterator &end) { m_data.erase(begin, end); }

void EventList::reserve(const size_t &size) { m_data.reserve(size); }

void EventList::resize(const size_t &size) {
  m_data.resize(size);
  for(unsigned int i = 0; i != size; ++i) {
    m_data[i] = Event(4 * m_eventType.size());
    m_data[i].setIndex(i);
  }
}

void EventList::push_back(const Event &evt) {
  m_data.push_back(evt);
  m_data.rbegin()->setIndex(m_data.size() - 1);
}

void EventList::emplace_back(const Event &evt) {
  m_data.emplace_back(evt);
  m_data.rbegin()->setIndex(m_data.size() - 1);
}
