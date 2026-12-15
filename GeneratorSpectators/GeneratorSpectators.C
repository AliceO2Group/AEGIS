#include "FairGenerator.h"
#include "GeneratorSpectators.h"
#include "Generators/GeneratorTGenerator.h"
#include <fairlogger/Logger.h>
#include "SimulationDataFormat/MCEventHeader.h"
#include <TRandom.h>
#include <algorithm>
#include <array>
#include <cmath>

class GeneratorSpectatorsO2 : public o2::eventgen::GeneratorTGenerator {

public:
  GeneratorSpectatorsO2() : GeneratorTGenerator("GeneratorSpectators", "GeneratorSpectators")
  {
    spec = new GeneratorSpectators();
    setTGenerator(spec);
  };

  ~GeneratorSpectatorsO2() { delete spec; };

  Bool_t Init() override
  {
    spec->Init();
    return true;
  }

  void updateHeader(o2::dataformats::MCEventHeader *eventHeader) final
  {
    // not updating the header, just printing particles for the time being
    LOG(info) << Form("--- Number of particles: %zu ---", mParticles.size());
    for (int i = 0; i < mParticles.size(); ++i) {
      auto &p = mParticles[i];
      LOG(info) << Form(
          "PdgCode: %d, FirstMother: %d, FirstDaughter: %d, LastDaughter: %d",
          p.GetPdgCode(), p.GetFirstMother(), p.GetFirstDaughter(),
          p.GetLastDaughter());
    }
  }

  GeneratorSpectators* getGenerator() const { return spec; }

private:
  GeneratorSpectators *spec = nullptr;
};


FairGenerator *GeneratorSingleNeutron(float mom = 2680.,
                                      float beamDiv = 0.000032,
                                      float beamDivMin = -999.,
                                      float beamDivMax = -999.,
                                      float beamCrossAngle = 0.,
                                      float beamCrossAngleMin = -999.,
                                      float beamCrossAngleMax = -999.,
                                      int beamCrossPlane = 2)
{
  auto wrap = new GeneratorSpectatorsO2();
  auto spec = wrap->getGenerator();
  spec->SetNpart(1);
  spec->SetParticle(2112);
  spec->SetMomentum(mom);
  spec->SetDirection(0, 0., 0., 1.);
  spec->SetDivergence(beamDiv);
  spec->SetSampleDivergence(beamDivMin, beamDivMax);
  spec->SetCrossing(beamCrossAngle, beamCrossPlane);
  spec->SetSampleCrossing(beamCrossAngleMin, beamCrossAngleMax);
  return wrap;
}

FairGenerator *GeneratorSingleProton(float mom = 2680.,
                                     float beamDiv = 0.000032,
                                     float beamDivMin = -999.,
                                     float beamDivMax = -999.,
                                     float beamCrossAngle = 0.,
                                     float beamCrossAngleMin = -999.,
                                     float beamCrossAngleMax = -999.,
                                     int beamCrossPlane = 2)
{
  auto wrap = new GeneratorSpectatorsO2();
  auto spec = wrap->getGenerator();
  spec->SetNpart(1);
  spec->SetParticle(2212);
  spec->SetMomentum(mom);
  spec->SetDirection(0, 0., 0., 1.);
  spec->SetDivergence(beamDiv);
  spec->SetSampleDivergence(beamDivMin, beamDivMax);
  spec->SetCrossing(beamCrossAngle, beamCrossPlane);
  spec->SetSampleCrossing(beamCrossAngleMin, beamCrossAngleMax);
  return wrap;
}

FairGenerator *GeneratorNeutrons(int nNeutrons = -1,
                                 float b = -1.,
                                 bool useFluctuation = false,
                                 float mom = 2680.,
                                 float beamDiv = 0.000032,
                                 float beamDivMin = -999.,
                                 float beamDivMax = -999.,
                                 float beamCrossAngle = 0.,
                                 float beamCrossAngleMin = -999.,
                                 float beamCrossAngleMax = -999.,
                                 int beamCrossPlane = 2)
{
  auto wrap = new GeneratorSpectatorsO2();
  auto spec = wrap->getGenerator();
  spec->SetParticle(2112);
  spec->SetImpactParameter(b);
  spec->SetNpartFluctuation(useFluctuation);
  spec->SetNpart(nNeutrons);
  spec->SetMomentum(mom);
  spec->SetDirection(0, 0., 0., 1.);
  spec->SetDivergence(beamDiv);
  spec->SetSampleDivergence(beamDivMin, beamDivMax);
  spec->SetCrossing(beamCrossAngle, beamCrossPlane);
  spec->SetSampleCrossing(beamCrossAngleMin, beamCrossAngleMax);
  return wrap;
}

FairGenerator *GeneratorProtons(int nProtons = -1,
                                float b = -1.,
                                bool useFluctuation = false,
                                float mom = 2680.,
                                float beamDiv = 0.000032,
                                float beamDivMin = -999.,
                                float beamDivMax = -999.,
                                float beamCrossAngle = 0.,
                                float beamCrossAngleMin = -999.,
                                float beamCrossAngleMax = -999.,
                                int beamCrossPlane = 2)
{
  auto wrap = new GeneratorSpectatorsO2();
  auto spec = wrap->getGenerator();
  spec->SetParticle(2212);
  spec->SetImpactParameter(b);
  // TODO: implement parameterizations for the number of protons produced
  // At the moment, those for the neutrons are used
  spec->SetNpartFluctuation(useFluctuation);
  spec->SetNpart(nProtons);
  spec->SetMomentum(mom);
  spec->SetDirection(0, 0., 0., 1.);
  spec->SetDivergence(beamDiv);
  spec->SetSampleDivergence(beamDivMin, beamDivMax);
  spec->SetCrossing(beamCrossAngle, beamCrossPlane);
  spec->SetSampleCrossing(beamCrossAngleMin, beamCrossAngleMax);
  return wrap;
}

class GeneratorSpectatorsRun2Kinematics : public GeneratorSpectators {

public:
  double SampleImpactParameter() { return fImpParDistr.GetRandom(); }
  double MeanNeutrons(double b) const { return fNeutronsVsImpPar.Eval(b); }
  double RelativeWidthNeutrons(double b) const { return fWidthNeutVsImpPar.Eval(b); }
};

class GeneratorSpectatorsRun2O2 : public o2::eventgen::GeneratorTGenerator {

public:
  GeneratorSpectatorsRun2O2(bool useFluctuation)
    : GeneratorTGenerator("GeneratorSpectatorsRun2", "Run 2 spectator nucleons"),
      mUseFluctuation(useFluctuation)
  {
    setTGenerator(&mSpectators);
  }

  GeneratorSpectatorsRun2Kinematics* getGenerator() { return &mSpectators; }
  void setImpactParameter(double b) { mConfiguredB = b; }

  Bool_t Init() override
  {
    mSpectators.Init();
    return GeneratorTGenerator::Init();
  }

  Bool_t generateEvent() override
  {
    if (!std::isfinite(mConfiguredB) || (mConfiguredB < 0. && mConfiguredB != -1.)) {
      LOG(error) << "Expected a non-negative spectator impact parameter or -1 to sample it";
      return kFALSE;
    }

    // Sample one impact parameter for the two colliding nuclei
    mEventB = mConfiguredB == -1. ? mSpectators.SampleImpactParameter() : mConfiguredB;
    mCounts.fill(0);
    // The Run 2 proton fit is stored up to 18 fm. Avoid extrapolating either fit beyond it.
    if (mEventB > 18.) {
      return kTRUE;
    }

    const double meanNeutrons = mSpectators.MeanNeutrons(mEventB);
    const double widthNeutrons = mSpectators.RelativeWidthNeutrons(mEventB);
    const double meanProtons = MeanProtons(mEventB);
    const double widthProtons = EvalPol4(mEventB, sRelativeWidthProtons);
    // Draw independently for A and C at the same impact parameter
    mCounts[0] = SampleMultiplicity(meanNeutrons, widthNeutrons, 1., 126);
    mCounts[1] = SampleMultiplicity(meanNeutrons, widthNeutrons, 1., 126);
    // Undo the approximate 70% ZP acceptance used in the Run 2 model
    mCounts[2] = SampleMultiplicity(meanProtons, widthProtons, 0.70, 82);
    mCounts[3] = SampleMultiplicity(meanProtons, widthProtons, 0.70, 82);
    return kTRUE;
  }

  Bool_t importParticles() override
  {
    constexpr std::array<int, 4> pdgCodes{2112, 2112, 2212, 2212};
    constexpr std::array<float, 4> directions{1., -1., 1., -1.};

    for (std::size_t i = 0; i < mCounts.size(); ++i) {
      // SetNpart(0) samples a multiplicity in GeneratorSpectators
      if (mCounts[i] == 0) {
        continue;
      }

      mSpectators.SetNpart(mCounts[i]);
      mSpectators.SetParticle(pdgCodes[i]);
      mSpectators.SetDirection(0., 0., 0., directions[i]);
      // Reuse the spectator kinematics and the O2 import of final-state particles
      if (!GeneratorTGenerator::generateEvent() || !GeneratorTGenerator::importParticles()) {
        return kFALSE;
      }
    }
    return kTRUE;
  }

  void updateHeader(o2::dataformats::MCEventHeader* eventHeader) override
  {
    eventHeader->SetB(mEventB);
    eventHeader->putInfo<double>(o2::dataformats::MCInfoKeys::impactParameter, mEventB);
  }

private:
  // Proton fits from fitfunp and ferrp in AliRoot's ZDC/fragmentsDD5TeV.root
  static constexpr std::array<double, 5> sMeanProtons{
    1.8565543913535256, -1.1329923267284712, 0.6300599357159591,
    -0.06099534918250063, 0.001609693021258012
  };
  static constexpr std::array<double, 5> sRelativeWidthProtons{
    1.5391136630229438, -0.5618986442615168, 0.09964522542716753,
    -0.008056866082648488, 0.0002514056798961333
  };

  static double EvalPol4(double b, const std::array<double, 5>& p)
  {
    return p[0] + b * (p[1] + b * (p[2] + b * (p[3] + b * p[4])));
  }

  static double MeanProtons(double b)
  {
    // Continue the quartic with its tangent below 2 fm and above 15 fm
    const double edge = std::clamp(b, 2., 15.);
    const auto& p = sMeanProtons;
    const double slope = p[1] + edge * (2. * p[2] + edge * (3. * p[3] + edge * 4. * p[4]));
    return EvalPol4(edge, p) + (b - edge) * slope;
  }

  int SampleMultiplicity(double mean, double relativeWidth, double acceptance, int maxCount) const
  {
    if (mean <= 0.) {
      return 0;
    }

    // AliRoot uses 0.68 times the relative width times the mean as the Gaussian sigma
    const double sigma = 0.68 * std::max(0., relativeWidth) * mean;
    const double value = mUseFluctuation && sigma > 0. ? gRandom->Gaus(mean, sigma) : mean;
    return static_cast<int>(std::clamp(value / acceptance, 0., static_cast<double>(maxCount)));
  }

  GeneratorSpectatorsRun2Kinematics mSpectators;
  bool mUseFluctuation;
  double mConfiguredB = -1.;
  double mEventB = 0.;
  std::array<int, 4> mCounts{}; // Neutrons A/C, protons A/C
};

// Use b = -1 to sample the impact parameter for each event
FairGenerator *GeneratorSpectatorsRun2(double b = -1.,
                                      bool useFluctuation = true,
                                      float mom = 2680.,
                                      float beamDiv = 0.000032,
                                      float beamDivMin = -999.,
                                      float beamDivMax = -999.,
                                      float beamCrossAngle = 0.,
                                      float beamCrossAngleMin = -999.,
                                      float beamCrossAngleMax = -999.,
                                      int beamCrossPlane = 2)
{
  auto wrap = new GeneratorSpectatorsRun2O2(useFluctuation);
  wrap->setImpactParameter(b);
  auto spec = wrap->getGenerator();
  spec->SetMomentum(mom);
  spec->SetDivergence(beamDiv);
  spec->SetSampleDivergence(beamDivMin, beamDivMax);
  spec->SetCrossing(beamCrossAngle, beamCrossPlane);
  spec->SetSampleCrossing(beamCrossAngleMin, beamCrossAngleMax);
  return wrap;
}
