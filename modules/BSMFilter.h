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

//------------------------------------------------------------------------------

#ifndef BSMFilter_h
#define BSMFilter_h

/** \class BSMFilter
 *
 *  Select particles which can be LLP candidates
 *
 *  \author A. Lessa
 *
 */

#include "classes/DelphesModule.h"
#include <vector>

class TIterator;
class TObjArray;

class BSMFilter: public DelphesModule
{
public:
  BSMFilter();
  ~BSMFilter();

  void Init();
  void Process();
  void Finish();

private:
  Double_t fPTMin; //!
  Double_t fMassMin; //!  
  Bool_t fInvert; //!

  std::vector<Int_t> fPdgCodes;
  std::vector<Int_t> fStatusCodes;  
  std::vector<Int_t> fCharges;

  TIterator *fItInputArray; //!

  const TObjArray *fInputArray; //!

  TObjArray *fOutputArray; //!
  TObjArray *fMothersArray; //!  
  TObjArray *fDirectDaughtersArray; //!
  TObjArray *fFinalDaughtersArray; //!
  TObjArray *fStableOthersArray; //!

  ClassDef(BSMFilter, 1)
};

#endif
