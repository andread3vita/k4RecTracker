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
                       std::optional<double> omega_factor, std::optional<double> z0_factor,
                       std::optional<double> sigma_tanLambda);

  bool Fit(std::string FitterType, int debug_lvl, std::optional<double> Beta_init, std::optional<double> Beta_final,
           std::optional<int> Beta_steps, std::optional<bool> FilterHits, bool RunFallback,
           const std::vector<int>& particleHypotheses, bool singleEvaluation, double MaxChi2Ndf);

  void CreateFilteredHits(edm4hep::TrackerHitPlaneCollection& out);

  // Fitted track with all the hits of the input track (also those not used by the fit, e.g. the
  // drift chamber hits of a silicon-only fallback), with the chi2, ndf and track states of the fit.
  edm4hep::MutableTrack& GetTrack_edm4hep() { return m_edm4hepTrack; }

  // Fitted track with the same chi2, ndf and track states, whose hits are only the filtered hits
  // added by CreateFilteredHits().
  edm4hep::MutableTrack& GetTrackWithFit_edm4hep() { return m_trackWithFit; }

  // Charge hypothesis (+1 or -1) of the seed, used for the fit.
  int GetCharge() { return m_chargeHypothesis; }

  // Set the reference point [cm] of the seed and of the AtIP track state (default: the origin).
  // Call before InitializeTrack().
  void SetVPPosition(TVector3 referencePoint) { m_vpReferencePoint = referencePoint; }

  static TMatrixDSym InitialCovarianceMatrixHelixToCartesian(const TMatrixDSym& helixCovariance,
                                                             const TVector3& positionCm, const TVector3& momentumGeV,
                                                             const TVector3& referencePointCm, int charge,
                                                             double magneticFieldTesla);

  TMatrixDSym CovarianceMatrixCartesianToHelix(const TMatrixDSym& C_cartesian, TVector3 Position_cm,
                                               TVector3 Momentum_gev, TVector3 RefPoint_cm, int Charge, double Bz);

  // Print the seed position [cm] and momentum [GeV/c].
  void PrintTrack_init() {

    std::cout << "GENFIT Initial position: (" << m_posInit.X() << ", " << m_posInit.Y() << ", " << m_posInit.Z() << ")"
              << std::endl;
    std::cout << "GENFIT Initial momentum: (" << m_momInit.X() << ", " << m_momInit.Y() << ", " << m_momInit.Z() << ")"
              << std::endl;
  }

  struct HelperInitialization {
    TVector3 Position;
    TVector3 Momentum;
    TMatrixDSym CovMatrix;
    int Charge;
    int NumHits;
  };

private:
  void CreateGenFitTrack(int particle_hypotesis, int debug_lvl);
  bool FitCore(const std::string& FitterType, int debug_lvl, std::optional<double> Beta_init,
               std::optional<double> Beta_final, std::optional<int> Beta_steps, std::optional<bool> FilterHits,
               bool NoMaterial);

  void CheckInitialization();

  void OrderHits(const edm4hep::Track& track, bool skipTrackOrdering);
  void OrderLoopersByTrajectory(double pTThresholdGeV);
  void SelectFirstArcHitsPhiLocal();
  void SelectFirstArcHitsZ(bool force, double pTThresholdGeV, double RadiusForDisplacedTracking);
  bool SelectHitsRANSACCircleXY(double toleranceMm);

  TMatrixDSym ComputeInitialCovarianceMatrix(double Bz, int Charge, std::optional<double> sigma_d0,
                                             std::optional<double> sigma_phi, std::optional<double> omega_factor,
                                             std::optional<double> z0_factor, std::optional<double> sigma_tanLambda);

  HelperInitialization ComputeInitialParameters(double Bz);

  // Seed of the current attempt: position [cm], momentum [GeV/c], covariance, charge and number
  // of fit hits.
  HelperInitialization GetInitialization() {

    return {m_posInit, m_momInit, m_covInit, m_chargeHypothesis, static_cast<int>(m_fitHits.size())};
  }

  edm4hep::TrackState UpdateTrackState(genfit::MeasuredStateOnPlane measuredState, TVector3 referencePointCm,
                                       int location);

  struct PendingFittedHit {
    TVector3 position;
    TMatrixDSym covariance;
    double du = 0.;
    double dv = 0.;
    TVector3 u;
    TVector3 v;
    uint64_t cellID = 0;
    int32_t hitIndex = 0;
  };

  bool m_looperOrderDone = false;

  std::optional<FastCircleFit> m_circle; // xy circle fit of all the hits [mm]

  int m_signedParticleHypothesis = 211;
  int m_chargeHypothesis = 1;
  int m_arcMode = 0;

  // Hit restrictions of a recovery attempt of Fit(), applied by InitializeTrack() before the seed
  bool m_siliconOnly = false;
  bool m_circleInliers = false;
  int m_thinTarget = 0;

  // InitializeTrack() configuration, replayed by every fit attempt of Fit()
  double m_radiusForDisplacedTracking = 0.; // [cm]
  bool m_useFirstHitAsReference = false;
  int m_initializationType = 1;
  std::optional<int> m_trackStateLocation; // edm4hep::TrackState location (no unit)
  std::optional<TVector3> m_initPosition;  // [cm]
  std::optional<TVector3> m_initMomentum;  // [GeV/c]
  double m_looperPTThreshold = 0.;         // [GeV/c]
  std::optional<double> m_sigmaD0;         // [mm]
  std::optional<double> m_sigmaPhi;        // [rad]
  std::optional<double> m_omegaFactor;     // dimensionless (relative to |omega|)
  std::optional<double> m_z0Factor;        // dimensionless (relative to |z_seed - z_ref|)
  std::optional<double> m_sigmaTanLambda;  // dimensionless

  bool m_skipTrackOrdering = false;

  edm4hep::Track m_originalTrack;

  TVector3 m_posInit = TVector3(0., 0., 0.);
  TVector3 m_momInit = TVector3(0., 0., 0.);
  TMatrixDSym m_covInit;

  std::unique_ptr<genfit::Track> m_genfitTrack;

  edm4hep::MutableTrack m_edm4hepTrack;
  edm4hep::MutableTrack m_trackWithFit;

  std::vector<std::size_t> m_fitHits;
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
