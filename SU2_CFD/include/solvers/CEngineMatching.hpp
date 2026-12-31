/*!
 * \file CEngineMatching.hpp
 * \brief Scalar nonlinear engine mass-flow matching.
 *
 * The fan-face static pressure is iteratively adjusted
 * to enforce mass conservation across the engine.
 *
 * A relaxed and safeguarded secant method is employed
 * to estimate the pressure correction.
 *
 * All pressure quantities are dimensional [Pa].
 * All mass-flow quantities are dimensional [kg/s].
 */

#pragma once

#include <cmath>
#include <algorithm>


/*--------------------------------------------------*/
/*           ENGINE MATCHING PARAMETERS             */
/*--------------------------------------------------*/

struct CEngineMatchingOptions {

  /*--- Relative mass-flow residual tolerance. ---*/

  double tolerance = 1.0e-5;


  /*--- Relaxation factor for the secant correction. ---*/

  double relaxation = 0.5;


  /*--- Initial pressure perturbation [Pa]. ---*/

  double pressurePerturbation = 100.0;


  /*--- Maximum pressure correction [Pa]. ---*/

  double maxPressureStep = 200.0;


  /*--- Minimum admissible absolute pressure [Pa]. ---*/

  double minPressure = 1.0;


  /*--- Minimum admissible intake mass flow [kg/s]. ---*/

  double minMassFlow = 1.0e-12;


  /*--- Minimum pressure difference for secant [Pa]. ---*/

  double minPressureDifference = 1.0e-6;


  /*--- Minimum magnitude of secant sensitivity [1/Pa]. ---*/

  double minSensitivity = 1.0e-12;

};


/*--------------------------------------------------*/
/*             ENGINE MATCHING STATE                */
/*--------------------------------------------------*/

struct CEngineMatchingState {

  /*--- Availability of a previous pressure-residual pair. ---*/

  bool initialized = false;


  /*--- Validity of the current mass-flow evaluation. ---*/

  bool valid = false;


  /*--- Current mass-matching convergence status. ---*/

  bool converged = false;


  /*--- Whether the secant sensitivity was accepted. ---*/

  bool usedSecant = false;


  /*--- Number of pressure updates performed. ---*/

  unsigned long updateCount = 0;


  /*--- Current engine boundary mass flow rates [kg/s]. ---*/

  double massFlowInlet = 0.0;

  double massFlowBypass = 0.0;

  double massFlowCore = 0.0;


  /*--- Dimensional and normalized mass residuals. ---*/

  double massResidual = 0.0;

  double relativeResidual = 0.0;


  /*--- Previous pressure-residual pair. ---*/

  double previousPressure = 0.0;

  double previousResidual = 0.0;


  /*--- Current and proposed fan-face pressures [Pa]. ---*/

  double currentPressure = 0.0;

  double nextPressure = 0.0;


  /*--- Applied pressure correction [Pa]. ---*/

  double pressureCorrection = 0.0;


  /*--- Estimated residual sensitivity [1/Pa]. ---*/

  double pressureSensitivity = 0.0;

};


/*--------------------------------------------------*/
/*          ENGINE MASS-MATCHING ALGORITHM          */
/*--------------------------------------------------*/

class CEngineMatching {

public:

  /*!
   * \brief Evaluate the engine mass-flow residual
   *        and compute a new fan-face pressure.
   *
   * The input mass flows are positive in their
   * respective physical engine flow directions.
   *
   * \param[in] massInlet  Intake mass flow [kg/s].
   * \param[in] massBypass Bypass mass flow [kg/s].
   * \param[in] massCore   Core mass flow [kg/s].
   * \param[in] pressure   Current fan-face pressure [Pa].
   * \param[in] options    Numerical matching parameters.
   * \param[in,out] state  Persistent matching state.
   *
   * \return Proposed fan-face static pressure [Pa].
   */

  static double Update(

      const double massInlet,
      const double massBypass,
      const double massCore,
      const double pressure,

      const CEngineMatchingOptions& options,

      CEngineMatchingState& state

  ) {

    /*----------------------------------------------*/
    /*          INITIALIZE CURRENT STATE            */
    /*----------------------------------------------*/

    state.massFlowInlet  = massInlet;
    state.massFlowBypass = massBypass;
    state.massFlowCore   = massCore;

    state.currentPressure = pressure;
    state.nextPressure = pressure;

    state.pressureCorrection = 0.0;
    state.pressureSensitivity = 0.0;

    state.valid = false;
    state.converged = false;
    state.usedSecant = false;


    /*----------------------------------------------*/
    /*              INPUT VALIDATION                */
    /*----------------------------------------------*/

    if (!std::isfinite(massInlet)  ||
        !std::isfinite(massBypass) ||
        !std::isfinite(massCore)   ||
        !std::isfinite(pressure)   ||
        massInlet <= options.minMassFlow ||
        massBypass < 0.0 ||
        massCore < 0.0 ||
        pressure < options.minPressure) {

      state.initialized = false;

      return pressure;

    }


    /*----------------------------------------------*/
    /*           ENGINE MASS-FLOW RESIDUAL          */
    /*----------------------------------------------*/

    state.massResidual =

        massInlet - massBypass - massCore;


    state.relativeResidual =

        state.massResidual / massInlet;


    if (!std::isfinite(state.relativeResidual)) {

      state.initialized = false;

      return pressure;

    }

    state.valid = true;


    /*----------------------------------------------*/
    /*              CONVERGENCE CHECK               */
    /*----------------------------------------------*/

    if (std::abs(state.relativeResidual)
        <= options.tolerance) {

      state.converged = true;

      return pressure;

    }


    /*----------------------------------------------*/
    /*          ESTIMATE PRESSURE SENSITIVITY       */
    /*----------------------------------------------*/

    double correction = 0.0;


    if (state.initialized) {

      const double deltaPressure =

          pressure - state.previousPressure;


      const double deltaResidual =

          state.relativeResidual
          - state.previousResidual;


      /*--- Avoid division by a small pressure change. ---*/

      if (std::abs(deltaPressure)
          > options.minPressureDifference) {

        const double sensitivity =

            deltaResidual / deltaPressure;


        /*
         * For the present engine configuration,
         * increasing fan-face static pressure is
         * expected to decrease the intake mass flow.
         *
         * Reject an inconsistent or nearly singular
         * secant sensitivity.
         */

        if (std::isfinite(sensitivity) &&
            sensitivity < -options.minSensitivity) {

          state.pressureSensitivity = sensitivity;


          correction =

              -options.relaxation
              * state.relativeResidual
              / sensitivity;


          state.usedSecant = std::isfinite(correction);

        }

      }

    }


    /*----------------------------------------------*/
    /*         INITIAL / FALLBACK PERTURBATION      */
    /*----------------------------------------------*/

    if (!state.usedSecant) {

      /*
       * Negative residual:
       * intake mass flow is insufficient.
       * Decrease fan-face static pressure.
       *
       * Positive residual:
       * intake mass flow is excessive.
       * Increase fan-face static pressure.
       */

      correction = std::copysign(

          options.pressurePerturbation,

          state.relativeResidual

      );

    }


    /*----------------------------------------------*/
    /*             PRESSURE SAFEGUARDS              */
    /*----------------------------------------------*/

    correction = std::max(

        -options.maxPressureStep,

        std::min(

            correction,

            options.maxPressureStep

        )

    );


    /*--- Enforce positive absolute pressure. ---*/

    const double newPressure = std::max(

        options.minPressure,

        pressure + correction

    );


    /*----------------------------------------------*/
    /*           STORE ITERATION HISTORY            */
    /*----------------------------------------------*/

    state.previousPressure = pressure;

    state.previousResidual = state.relativeResidual;

    state.initialized = true;


    state.nextPressure = newPressure;

    state.pressureCorrection =

        newPressure - pressure;


    if (state.pressureCorrection != 0.0)

      ++state.updateCount;


    return newPressure;

  }

};