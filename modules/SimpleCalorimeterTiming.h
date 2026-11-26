
/*
 *  Delphes: a framework for fast simulation of a generic collider experiment
 *  Copyright (C) 2012-2014  Universite catholique de Louvain (UCL), Belgium
 *
 *  This program is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#ifndef SimpleCalorimeterTiming_h
#define SimpleCalorimeterTiming_h

/** \class SimpleCalorimeterTiming
 *
 *  Fills SimpleCalorimeterTiming towers, performs SimpleCalorimeterTiming resolution smearing,
 *  and creates energy flow objects (tracks, photons, and neutral hadrons).
 *  This modified version of SimpleCalorimeter includes cuts on the calorimeter
 *  geometry and readout time, so particles created outside the calorimeter volume
 *  or outside its readout time window are ignored.
 *
 *  \author P. Demin - UCL, Louvain-la-Neuve
 *  \author A. Lessa - UFABC
 *
 */

#include "classes/DelphesModule.h"
#include "TLorentzVector.h"

#include <map>
#include <set>
#include <vector>

class TObjArray;
class DelphesFormula;
class Candidate;

class SimpleCalorimeterTiming: public DelphesModule
{
public:
  SimpleCalorimeterTiming();
  ~SimpleCalorimeterTiming();

  void Init();
  void Process();
  void Finish();

private:
  typedef std::map<Long64_t, Double_t> TFractionMap; //!
  typedef std::map<Double_t, std::set<Double_t> > TBinMap; //!

  Candidate *fTower;
  Double_t fTowerEta, fTowerPhi, fTowerEdges[4];
  Double_t fTowerEnergy;
  Double_t fTrackEnergy;

  Double_t fTowerTime;
  Double_t fTrackTime;

  Double_t fTowerRmax;

  Double_t fTowerTimeWeight;
  Double_t fTrackTimeWeight;

  Int_t fTowerTrackHits, fTowerPhotonHits, fNTimeHits;

  Double_t fEnergyMin;

  Double_t fEnergySignificanceMin;

  Double_t fTrackSigma;

  Bool_t fSmearTowerCenter;

  Bool_t fIsEcal; //!

  Double_t fTmin, fTmax; //!
  Double_t fTmin_ns, fTmax_ns; //!

  Double_t fRadius, fRadiusMax, fHalfLength, fHalfLengthMax; //!
  Double_t fRadius_mm, fRadiusMax_mm, fHalfLength_mm, fHalfLengthMax_mm; //!


  TFractionMap fFractionMap; //!
  TBinMap fBinMap; //!

  std::vector<Double_t> fEtaBins;
  std::vector<std::vector<Double_t> *> fPhiBins;

  std::vector<Long64_t> fTowerHits;

  std::vector<Double_t> fTowerFractions;

  std::vector<Double_t> fTrackFractions;

  DelphesFormula *fResolutionFormula; //!

  TIterator *fItParticleInputArray; //!
  TIterator *fItTrackInputArray; //!

  const TObjArray *fParticleInputArray; //!
  const TObjArray *fTrackInputArray; //!

  TObjArray *fTowerOutputArray; //!

  TObjArray *fEFlowTrackOutputArray; //!
  TObjArray *fEFlowTowerOutputArray; //!

  TObjArray *fTowerTrackArray; //!
  TIterator *fItTowerTrackArray; //!

  void FinalizeTower();
  Double_t LogNormal(Double_t mean, Double_t sigma);
  Bool_t AcceptVertex(TLorentzVector particlePosition);

  ClassDef(SimpleCalorimeterTiming, 1)
};

#endif
