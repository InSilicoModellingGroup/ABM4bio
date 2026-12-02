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
#ifndef _BIOLOGICAL_CELL_H_
#define _BIOLOGICAL_CELL_H_
// =============================================================================
#include "./global.h"
#include "./biology.h"
#include "./biochemical.h"
#include "./cell_protrusion.h"
#include "./obstacles.h"
#include "./io_flux.h"
#include "./regulatory_network.h"
// =============================================================================
namespace bdm {
// =============================================================================
class BiologicalCell : public bdm::neuroscience::NeuronSoma {
BDM_AGENT_HEADER(BiologicalCell, bdm::neuroscience::NeuronSoma, 1);
//
public:
  // local enumerator that monitors the phase of a cell's circle
  enum Phase {
    Ap =-1,
    I0 =0, G1 =1, Sy =2, G2 =3, Di =4, Tr =5
  };
//
public:
  BiologicalCell() {}
  explicit BiologicalCell(int p, const bdm::Double3& xyz) : bdm::neuroscience::NeuronSoma(xyz) {
    phenotype_ = p;
    phase_ = BiologicalCell::Phase::I0;
    age_ = 1;
    cycle_time_ = 0;
    polarize_ = eye();
    can_apoptose_ = can_grow_ = can_divide_ = can_migrate_ = can_transform_ = can_polarize_ = can_protrude_ = false;
    monitor_cycle_ = false;
    trail_ = 0.0;
    n_divisions_ = n_trasformations_ = n_protrusions_ = 0;
    params_ = 0; // nullify pointer...
  }
  //
  void Initialize(const bdm::NewAgentEvent& event) override {
    NeuronSoma::Initialize(event);
    // if cell divides then attributes have to be initialized
    if (auto* mother = dynamic_cast<BiologicalCell*>(event.existing_agent))
      {
        if (event.GetUid() == bdm::CellDivisionEvent::kUid)
          {
            phenotype_ = mother->GetPhenotype();
            phase_ = BiologicalCell::Phase::I0;
            SetAge(); // ...age cannot be inherited
            ResetCycleTime();
            ResetDivisionTimer();
            polarize_ = mother->GetPolarization();
            can_apoptose_  = mother->GetCanApoptose();
            can_grow_      = mother->GetCanGrow();
            can_divide_    = mother->GetCanDivide();
            can_migrate_   = mother->GetCanMigrate();
            can_transform_ = mother->GetCanTransform();
            can_polarize_  = mother->GetCanPolarize();
            can_protrude_  = mother->GetCanProtrude();
            monitor_cycle_ = mother->GetMonitorCycle();
            ResetTrail(); // ...trail cannot be inherited
            n_divisions_ = 0; mother->IncrementNumberOfDivisions();
            n_trasformations_ = 0; // ...index is initialized
            n_protrusions_ = 0; // ...index is initialized
            params_ = mother->params_; // copy parameters pointer...
            const std::string name = params_->get<std::string>("phenotype_ID/" + std::to_string(phenotype_));
            if (params_->get<int>(name + "/mechanism_order") == 12 &&
                params_->have_parameter<double>(name + "/can_divide/doubling_time_h"))
              phase_ = BiologicalCell::Phase::G1; // both daughters start G1 immediately
            CheckAndFixDiameter(); mother->CheckAndFixDiameter();
            rn_ = mother->rn_; // copy all member data
            rn_.time = 0.0; // ...but reset the time of the regulatory network
          }
        else
          ABORT_("an exception is caught");
      }
  }
  //
  void SetPhenotype(int p) { phenotype_ = p; }
  int GetPhenotype() const { return phenotype_; }
  //
  void SetPhase(int p) { phase_ = static_cast<BiologicalCell::Phase>(p); }
  int GetPhase() const { return phase_; }
  //
  void SetAge(unsigned int a =1) { age_ = a; }
  int  GetAge() const { return age_; }
  void IncrementAge() { age_++; }
  //
  void ResetCycleTime() { cycle_time_ = 0; }
  void SetCycleTime(unsigned int a =0) { cycle_time_ = a; }
  int  GetCycleTime() const { return cycle_time_; }
  void IncrementCycleTime() { cycle_time_ += 1; }
  // Optional mechanism-12 cycle clock; sampled duration drives all three phases.
  void AdvanceDivisionTimer();
  bool DivisionTimerReady() const;
  void ResetDivisionTimer() { division_target_h_ = 0.0; division_elapsed_h_ = 0.0; }
  //
  void SetPolarization(const bdm::Double3x3& p) { polarize_ = p; }
  const bdm::Double3x3& GetPolarization() const { return polarize_; }
  const double& GetPolarization(size_t i, size_t j) const { return polarize_[i][j]; }
  //
  void SetCanApoptose(bool flag) { can_apoptose_ = flag; }
  bool GetCanApoptose() const { return can_apoptose_; }
  //
  void SetCanGrow(bool flag) { can_grow_ = flag; }
  bool GetCanGrow() const { return can_grow_; }
  //
  void SetCanDivide(bool flag) { can_divide_ = flag; }
  bool GetCanDivide() const { return can_divide_; }
  //
  void SetCanMigrate(bool flag) { can_migrate_ = flag; }
  bool GetCanMigrate() const { return can_migrate_; }
  //
  void SetCanTransform(bool flag) { can_transform_ = flag; }
  bool GetCanTransform() const { return can_transform_; }
  //
  void SetCanPolarize(bool flag) { can_polarize_ = flag; }
  bool GetCanPolarize() const { return can_polarize_; }
  //
  void SetCanProtrude(bool flag) { can_protrude_ = flag; }
  bool GetCanProtrude() const { return can_protrude_; }
  //
  void SetMonitorCycle(bool flag) { monitor_cycle_ = flag; }
  bool GetMonitorCycle() const { return monitor_cycle_; }
  //
  void ResetTrail() { trail_ = 0.0; }
  void UpdateTrail(double d) { trail_ += d; }
  double GetTrail() const { return trail_; }
  //
  bdm::Double3 GetActiveDisplacement () const { return active_displacement_; }
  bdm::Double3 GetPassiveDisplacement() const { return passive_displacement_; }
  bdm::Double3 GetDisplacement() const { return active_displacement_+passive_displacement_; }
  double GetDisplacement(size_t i) const { return active_displacement_[i]+passive_displacement_[i]; }
  //
  void IncrementNumberOfDivisions() { ++n_divisions_; }
  int GetNumberOfDivisions() const { return n_divisions_; }
  //
  void IncrementNumberOfTrasformations() { ++n_trasformations_; }
  int GetNumberOfTrasformations() const { return n_trasformations_; }
  //
  void IncrementNumberOfProtrusions() { ++n_protrusions_; }
  int GetNumberOfProtrusions() const { return n_protrusions_; }
  //
  void SetParametersPointer(Parameters* p) { params_ = p; }
  Parameters* params() const { return params_; }
  //
  RegulatoryNetworkData& SetRegulatoryNetworkData () { return rn_; }
  const RegulatoryNetworkData& GetRegulatoryNetworkData () const { return rn_; }
  //
  void RunRegulatoryNetwork();
  void RunBiochemics();
  bool CheckPositionValidity();
  bool CheckApoptosisAging();
  bool CheckApoptosis();
  bool CheckAfterApoptosis();
  bool CheckQuiescenceAfterDivision();
  bool CheckMigration();
  bool CheckTransformation();
  bool CheckPolarization();
  bool CheckProtrusion();
  bool CheckGrowth();
  bool CheckTransformationAndDivision();
  bool CheckAsymmetricDivision();
  bool CheckDivision();
  void Set2DeleteProtrusions();
  //
//
private:
  //
  void CheckAndFixDiameter();
  bool CheckProtrusionAxis(bdm::Double3 axis);
  //
//
private:
  // index to designate the cell phenotype
  int phenotype_ = 0; // WARNING: phenotype ID must be >=0
  // cell circle phase
  BiologicalCell::Phase phase_ = BiologicalCell::Phase::I0;
  // cell age (non-fractional time) and cell-cycle time
  int age_ = 1, cycle_time_ = 0;
  double division_target_h_ = 0.0;
  double division_elapsed_h_ = -1.0; // -1: initialize from the input cell phase/age
  // cell polarization axes
  bdm::Double3x3 polarize_ = eye();
  // flags to designate (individual) cell behaviour
  bool can_apoptose_, can_grow_, can_divide_, can_migrate_, can_transform_, can_polarize_, can_protrude_;
  bool monitor_cycle_;
  // total cell trail (displacement) between user-defined time points
  double trail_ = 0.0;
  bdm::Double3 active_displacement_ = {0.0, 0.0, 0.0};
  bdm::Double3 passive_displacement_ = {0.0, 0.0, 0.0};
  // index to keep track of the (individual) cell divisions & trasformations
  // and total number of filopodium or/and neurite (outgrowth) protrusions
  int n_divisions_ = 0, n_trasformations_ = 0, n_protrusions_ = 0;
  // pointer to all simulation parameters
  mutable
  Parameters* params_ = 0;
  // list of cell protrusions (filopodia or neurites)
  std::vector<bdm::Double3> protrusions_;
  // data of the cell's regulatory network
  RegulatoryNetworkData rn_;
};
// =============================================================================
} // ...end of namespace
// =============================================================================
#endif // _BIOLOGICAL_CELL_H_
// =============================================================================
