// =============================================================================
//
//   Copyright (C) 2020-2024 Vasileios Vavourakis (vasvav@gmail.com)
//   All Rights Reserved.
//
//   Licensed under the GNU General Public License v3.0 (the "License").
//   See the LICENSE file provided in this project details the License.
//   You cannot use this file except in compliance with the License.
//
// =============================================================================

// =============================================================================
#ifndef _BIOCHEMICAL_H_
#define _BIOCHEMICAL_H_
// =============================================================================
#include "biodynamo.h"
// =============================================================================
enum Biochemical {
  N_A = -1,
  RAD = 0,
  OH_ = 1, O2 = 2, O3 = 3, H2O = 4, H2O2 = 5, N2 = 6, NO_ = 7, NO2 = 8, NO3 = 9,
  Gluc = 20,
  VEGF = 21, PDGF = 22, PlGF = 23, Ang1 = 24, Ang2 = 25, EGF = 26, TGFa = 27, TGFb = 28, bFGF = 29,
  TNF  = 41, IFNG = 42, IGF1 = 43,
  NGF  = 61, BDNF = 62,
  Drug_1 = 101, Drug_2 = 102, Drug_3 = 103,
  IL1a = 500, IL1b = 501, IL4 = 504, IL10 = 510, IL16 = 516, IL18 = 518,
  ADM = 600, ANXA1 = 601, BAG6 = 602, BTLA = 603, CCL3 = 604, CCL5 = 605, CD257 = 606, CD40LG = 607, CSF1 = 608, CTSG = 609,
  CXCL16 = 610, FLT3LG = 611, GAS6 = 612, GRN = 613, GZMA = 614, LGALS9 = 615, MDK = 616, MIF = 617, NAMPT = 618, NMU = 619,
  PF4 = 620, PF4V1 = 621, RETN = 622, XCL1 = 623, XCL2 = 624, TNFSF4 = 625, TNFSF8 = 626, TNFSF13 = 627, TNFSF14 = 628,
  ECM = 999
};
// =============================================================================
#endif // _BIOCHEMICAL_H_
// =============================================================================
