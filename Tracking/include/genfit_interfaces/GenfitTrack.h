/*
 * Copyright (c) 2020-2024 Key4hep-Project.
 *
 * This file is part of Key4hep.
 * See https://key4hep.github.io/key4hep-doc/ for further info.
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

#ifndef GENFIT_TRACK_H
#define GENFIT_TRACK_H

#include <memory>
#include <ranges>
#include <stdexcept>
#include <string>
#include <vector>

#include <TVector3.h>

#include <AbsBField.h>
#include <AbsFitterInfo.h>
#include <AbsMeasurement.h>
#include <AbsTrackRep.h>
#include <DAF.h>
#include <EventDisplay.h>
#include <FieldManager.h>
#include <GenfitTrack.h>
#include <KalmanFitter.h>
#include <KalmanFitterInfo.h>
#include <KalmanFitterRefTrack.h>
#include <MaterialEffects.h>
#include <RKTrackRep.h>
#include <Track.h>

#include <TGeoNavigator.h>

#include "DD4hep/Detector.h"
#include "DD4hep/Fields.h"
#include "DDRec/Vector3D.h"
#include "DDSegmentation/BitFieldCoder.h"

#include "detectorCommon/WireTracker_info.h"

#include "edm4hep/MutableTrack.h"
#include "edm4hep/TrackCollection.h"

#include "FastCircleSeed.h"
#include "GenfitField.h"
#include "GenfitPlanarMeasurement.h"
#include "GenfitWireMeasurement.h"
#include "utils.h"

/** @class GenfitTrack
 *
 *  Internal helper class that bridges an EDM4hep track with the GENFIT track representation.
 *  This class is responsible for preparing, initializing, and managing the GENFIT track object,
 *  starting from an EDM4hep `edm4hep::Track`, and performing the track fit using the GENFIT library.
 *
 *  The `GenfitTrack` encapsulates the logic required to:
 *    - extract and convert the track parameters (position, momentum, charge)
 *    - create and configure the appropriate `genfit::AbsTrackRep` based on the particle hypothesis
 *    - construct the `genfit::Track` object including measurement hits
 *    - execute the GENFIT fitting procedure
 *
 *  The class maintains access to both the EDM4hep and GENFIT representations of the track, and stores
 *  relevant geometry information such as the wire tracker info description and segmentation decoder.
 *
 *
 *  Author: Andrea De Vita
 *  Date  : 2025-11
 *
 */

namespace GenfitInterface {

class GenfitTrack {
public:
  GenfitTrack(const edm4hep::Track& track, const bool skipTrackOrdering = false,
              const dd4hep::rec::WireTracker_info_struct* wire_info = nullptr,
              const dd4hep::DDSegmentation::BitFieldCoder* decoder = nullptr,
              const GenfitInterface::GenfitField* fieldMap = nullptr);

  ~GenfitTrack();

  void InitializeTrack(double RadiusForDisplacedTracking, bool UseFirstHitAsReference, int InitializationType,
                       std::optional<int> TrackStateLocation, std::optional<TVector3> Init_position,
                       std::optional<TVector3> Init_momentum, double LooperPTThreshold, double MomentumSeedOverride,
                       std::optional<double> sigma_d0, std::optional<double> sigma_phi,
                       std::optional<double> sigma_omega, std::optional<double> sigma_z0,
                       std::optional<double> sigma_tanLambda);

  /**
   * @brief Fit the track with the standard attempt chain.
   *
   * Runs an optional cheap probe (a primary attempt with `probeSteps` annealing steps, accepted
   * if it converges), then the primary attempt (automatic hit selection) and, when `RunFallback`
   * is set, the complete fallback chain (forced z-based first arc, silicon-only hits,
   * dominant-circle inliers, a thinned hit set, the momentum-seed scan at the looper scale, fits
   * without material effects - plain and thinned - and the z-phi chain as last resort). The chain
   * stops at the first success.
   *
   * Every attempt is executed on a fresh internal instance (same hit ordering) so that no state
   * of a failed attempt can leak into the next one. Each
   * attempt is run for every particle hypothesis (only the first one if `singleEvaluation` is
   * set) and the best chi2/ndf is kept.
   *
   * On success the fitted state of the winning attempt is adopted by this object and the track
   * is ready to be saved (GetTrack_edm4hep()/CreateFilteredHits()); on failure the object is
   * unchanged and the track must be discarded. InitializeTrack() must be called first.
   *
   * @param RunFallback       run the complete fallback chain after a failed primary attempt
   * @param particleHypotheses PDG codes to try (e.g. {11,13,211,321,2212})
   * @param singleEvaluation  fit only the first particle hypothesis
   * @param probeSteps        annealing steps of the cheap probe (0 disables it)
   */
  bool Fit(std::string FitterType, int debug_lvl, std::optional<double> Beta_init, std::optional<double> Beta_final,
           std::optional<int> Beta_steps, std::optional<bool> FilterHits, bool RunFallback,
           const std::vector<int>& particleHypotheses, bool singleEvaluation, int probeSteps);

  // Create the filtered hits collected by Fit() in the given output collection and relate
  // them to the filtered-hit track. The hits must be created in the collection where they
  // will live: an EDM4hep object cannot be shared between two collections. Call this at most
  // once per fitted track (it consumes the pending hits).
  void CreateFilteredHits(edm4hep::TrackerHitPlaneCollection& out);

  edm4hep::MutableTrack& GetTrack_edm4hep() { return m_edm4hepTrack; }
  edm4hep::MutableTrack& GetTrackWithFit_edm4hep() { return m_trackWithFit; }

  int GetCharge() { return m_chargeHypothesis; }

  void SetVPPosition(TVector3 referencePoint) { m_vpReferencePoint = referencePoint; }

  static TMatrixDSym InitialCovarianceMatrixHelixToCartesian(const TMatrixDSym& helixCovariance,
                                                             const TVector3& positionCm, const TVector3& momentumGeV,
                                                             const TVector3& referencePointCm, int charge,
                                                             double magneticFieldTesla);

  TMatrixDSym CovarianceMatrixCartesianToHelix(const TMatrixDSym& C_cartesian, // 6x6,
                                               TVector3 Position_cm, TVector3 Momentum_gev, TVector3 RefPoint_cm,
                                               int Charge, double Bz);

  void PrintTrack_init() {

    std::cout << "GENFIT Initial position: (" << m_posInit.X() << ", " << m_posInit.Y() << ", " << m_posInit.Z() << ")"
              << std::endl;
    std::cout << "GENFIT Initial momentum: (" << m_momInit.X() << ", " << m_momInit.Y() << ", " << m_momInit.Z() << ")"
              << std::endl;
  }

  struct HelperInitialization {
    TVector3 Position;     // in cm
    TVector3 Momentum;     // in GeV/c
    TMatrixDSym CovMatrix; // in cm and GeV units
    int Charge;
    int NumHits;
  };

private:

  // Machinery of the fit attempt chain (used by Fit()): build the GENFIT track of one attempt
  // on the selection made by InitializeTrack()/RestrictTo* and run one core fit on it.
  void CreateGenFitTrack(int particle_hypotesis, int debug_lvl);
  bool RestrictToSiliconHits();
  void RestrictToEvenlySpacedHits(std::size_t target);
  bool RestrictToCircleInliers(double toleranceMm);
  bool FitCore(std::string FitterType, int debug_lvl, std::optional<double> Beta_init, std::optional<double> Beta_final,
               std::optional<int> Beta_steps, std::optional<bool> FilterHits, bool NoMaterial);

  HelperInitialization GetInitialization() {

    return {m_posInit, m_momInit, m_covInit, m_chargeHypothesis, static_cast<int>(m_fitHits.size())};
  }

  edm4hep::Track m_originalTrack;

  void CheckInitialization();
  void OrderHits(const edm4hep::Track& track, bool skipTrackOrdering);
  //! Rebuild the trajectory order of a looping track (turns by radius, phi within a turn).
  //! The distance-from-anchor order of OrderHits only holds up to the first turning point.
  void OrderLoopersByTrajectory(double pTThresholdGeV);
  bool m_looperOrderDone = false;
  void SelectFirstArcHits();
  //! z-based first-arc selection (pre-z-phi): alternative arc identification used as a
  //! recovery attempt when the main fit fails. See SelectFirstArcHits for the z-phi version.
  void SelectFirstArcHitsZ(bool force, double pTThresholdGeV, double RadiusForDisplacedTracking);

  // First arc for identified loopers from phi_local only (works at theta ~ 90 deg where the z
  // ordering degenerates). phi = angle around the fitted circle center, radial = distance from
  // that center (turns of a spiraling track differ in radius), anchor = the trajectory start
  // (hit closest to the reference point). The returned indices are in trajectory order,
  // oriented by the radial decrease of an energy-losing track.
  std::vector<std::size_t> FirstArcPhiChain(const std::vector<double>& phi, const std::vector<double>& radial,
                                            std::size_t anchor) const;

  TMatrixDSym ComputeInitialCovarianceMatrix(double Bz, int Charge, std::optional<double> sigma_d0,
                                             std::optional<double> sigma_phi, std::optional<double> sigma_omega,
                                             std::optional<double> sigma_z0, std::optional<double> sigma_tanLambda);

  HelperInitialization ComputeInitialParameters(double Bz);

  edm4hep::TrackState UpdateTrackState(genfit::MeasuredStateOnPlane measuredState, TVector3 referencePointCm,
                                       int location);

  int m_signedParticleHypothesis = 211;
  int m_chargeHypothesis = 1;
  // First-arc selection mode for one fit attempt (see Fit()):
  //   0 = automatic (z-based arc for loopers, all hits otherwise)
  //   1 = force the z-based arc identification
  //   2 = force the z-phi chain identification
  //   3 = all the hits (no arc identification; the campaign-era behavior)
  int m_arcMode = 0;

  // Initialization configuration recorded by InitializeTrack() and replayed by every fit
  // attempt of Fit() (each attempt re-runs the initialization with its own momentum seed).
  struct InitConfig {
    double radiusForDisplacedTracking = 0.;
    bool useFirstHitAsReference = false;
    int initializationType = 1;
    std::optional<int> trackStateLocation;
    std::optional<TVector3> initPosition;
    std::optional<TVector3> initMomentum;
    double looperPTThreshold = 0.;
    std::optional<double> sigmaD0;
    std::optional<double> sigmaPhi;
    std::optional<double> omegaFactor;
    std::optional<double> z0Factor;
    std::optional<double> sigmaTanLambda;
  };
  InitConfig m_initConfig;
  bool m_initialized = false;
  bool m_skipTrackOrdering = false;

  TVector3 m_posInit = TVector3(0., 0., 0.);
  TVector3 m_momInit = TVector3(0., 0., 0.);
  TMatrixDSym m_covInit;

  std::unique_ptr<genfit::Track> m_genfitTrack;

  edm4hep::MutableTrack m_edm4hepTrack;
  edm4hep::MutableTrack m_trackWithFit;

  // Indices of the hits used for seeding and fitting: all of them, or only the
  // hits of the first arc for looping tracks (see SelectFirstArcHits)
  std::vector<std::size_t> m_fitHits;

  // Fitted hit data collected by Fit() when hit filtering is enabled, waiting to be created
  // in the caller's output collection by CreateFilteredHits()
  struct PendingFittedHit {
    TVector3 position;
    TMatrixDSym covariance;
    double du = 0.;
    double dv = 0.;
    TVector3 u;
    TVector3 v;
    uint64_t cellID = 0;  // cellID of the digi hit measured at this point
    int32_t hitIndex = 0; // index of that digi hit in the fitted track's hit list
  };
  std::vector<PendingFittedHit> m_pendingFittedHits;

  TVector3 m_vpReferencePoint{0., 0., 0.};
  TVector3 m_firstHitReferencePoint{0., 0., 0.};
  TVector3 m_lastHitReferencePoint{0., 0., 0.};

  const dd4hep::rec::WireTracker_info_struct* m_wireInfo;
  const dd4hep::DDSegmentation::BitFieldCoder* m_dcDecoder;
  const GenfitInterface::GenfitField* m_fieldMap;
};

} // namespace GenfitInterface

#endif // GenfitTrack
