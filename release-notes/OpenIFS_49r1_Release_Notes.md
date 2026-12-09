# OpenIFS 49r1 Release Notes

## Overview

OpenIFS 49r1 is based on ECMWF IFS Cycle 49r1, which was operational from 12 November 2024 until it was superseded by Cycle 50r1 on 12 May 2026, and updates the forecast model, input data, build system, and test environment relative to OpenIFS 48r1.1.

OpenIFS contains the forecast-model components of IFS Cycle 49r1. Not all capabilities described in the IFS documentation are included in OpenIFS; in particular, data assimilation and operational production systems are outside its scope.

Results should not be expected to be bit-identical to OpenIFS 48r1.1. Users should start from the supplied 49r1 configuration, namelists and cycle-matched input data rather than reusing a complete 48r1.1 experiment setup.

## Scientific changes

### Atmospheric composition

Cycle 49r1 includes changes to aerosol treatment and methane oxidation for configurations using the relevant atmospheric-composition processes. **[7,9–10]**

With the relevant methane-oxidation and greenhouse-gas options enabled, the stratospheric water-vapour relaxation limit can follow the time-varying methane concentration. **[7,10]**

Additional aerosol thermodynamic, ageing and chemistry options are available for atmospheric-composition configurations but are not necessarily active in the standard OpenIFS configuration. **[9,11]**

### Convection, clouds and turbulence

Cycle 49r1 includes changes to convection and related physical parametrisations, including revisions to convective detrainment and downdraughts. **[6,7]**

Additional controls are available for some convection, cloud, precipitation and turbulence processes. Some are inactive in the standard OpenIFS configuration and are primarily relevant to customised physics configurations.

### Dynamics

Cycle 49r1 includes changes to the dynamics and semi-Lagrangian transport implementation. **[14]** No configuration changes are required for standard OpenIFS experiments.

Users with customised dynamics, vertical-coordinate, geometry or advection settings should reapply their changes to the supplied 49r1 configuration and validate the resulting experiment.

### Land surface and near-surface atmosphere

Cycle 49r1 includes:

- revised vegetation and leaf-area-index fields;
- a new treatment of soil-moisture stress;
- improved treatment of snow beneath forests;
- changes to the treatment of 2 m temperature; and
- activation of the urban-surface representation using an additional urban tile. **[3–5]**

These changes can affect results over land compared with OpenIFS 48r1.1.

OpenIFS 49r1 uses **climate.v021**, which includes corrections and updates relative to the climate data originally used operationally with IFS Cycle 49r1, including changes to urban and wetland fields.

### Ocean waves and atmosphere–wave coupling

Cycle 49r1 includes revised wave-model physics and atmosphere–wave interaction, including changes to wind input and sea-state-dependent surface exchange. **[12,13]**

These changes apply to wave-enabled and coupled experiments; atmosphere-only OpenIFS experiments do not enable wave coupling automatically.

### Radiation and aerosol optics

Cycle 49r1 extends the radiation configuration with more flexible aerosol and cloud optical properties and additional gas-optics options. **[7–9]**

OpenIFS includes the corresponding forecast-model interfaces, although alternative options are active only when explicitly configured.

### Stochastic physics

Cycle 49r1 introduces **Stochastically Perturbed Parametrisations (SPP)**, replacing SPPT in IFS ensemble configurations. SPP represents model uncertainty by perturbing parameters associated with individual physical processes. **[1,2]**

OpenIFS users running stochastic ensemble experiments should start from the supplied 49r1 `NAMSPP` configuration because the SPP namelist differs from 48r1.1.

This change does not affect deterministic integrations unless stochastic physics is enabled.

## Single-column model

OpenIFS 49r1 includes changes to the single-column model (SCM), including turbulent kinetic energy transport, cloud processing and surface roughness configuration.

Some capabilities are optional and are not exercised by the standard SCM test configuration. Users with customised SCM experiments should start from the supplied 49r1 configuration and validate existing experiments after migration. **[15,16]**

## Input data and namelists

OpenIFS input data and namelists are cycle dependent. **OpenIFS 48r1.1 experiment data and complete namelists should not be assumed to be compatible with OpenIFS 49r1.**

Users should:

- start from the supplied 49r1 namelists;
- use the matching 49r1 radiation and static data;
- use **climate.v021** for the required grid;
- use cycle-matched initial and boundary data; and
- reapply experiment-specific namelist changes individually.

### `NAMNUDGLH`

The supplied OpenIFS 49r1 3-D namelist contains a `NAMNUDGLH` group. Users migrating customised 48r1.1 namelists should retain this group even when latent-heating nudging is disabled:

```text
&NAMNUDGLH
/
```

The presence of the group does not enable latent-heating nudging.

### Surface input data

Configurations that read ECMWF surface-variability fields require the wetland-fraction field (`paramId 200026`). This requirement does not mean that online wetland emissions are enabled.

Users should use the supplied OpenIFS 49r1 experiment data rather than reusing complete 48r1.1 surface datasets.

### Stochastic-physics namelists

Users of stochastic physics should regenerate `NAMSPP` from the supplied 49r1 template and reapply their experiment-specific settings.

The following 48r1.1 settings have related settings in the 49r1 configuration:

| OpenIFS 48r1.1 setting | Related OpenIFS 49r1 setting |
|---|---|
| `SHIFTSEED` | `ISHIFTSEED` |
| `RESETSEEDFRQ` | `IRESETSEEDFRQ` |
| `SPP_RDPATINIT` | `CLSPP_RDPATINIT` |
| `SPP_WRPATTRUN` | `CLSPP_WRPATTRUN` |

These should not be treated as mechanical substitutions without checking the intended configuration.

## Technical changes

OpenIFS 49r1 updates the standalone dependency set, including ECMWF libraries such as ecBuild, ecCodes, eckit, fckit, metkit, FDB and MultIO.

With IFS CY49R1, the ECMWF wave model, ecWAM, is now available as open-source software under the Apache License 2.0. In OpenIFS 49r1, ecWAM v1.0 is bundled under ifs-source/contrib/ecwam.

### Build requirements

A clean build is recommended when moving from OpenIFS 48r1.1 to 49r1.

The complete standard build has an effective minimum requirement of **CMake 3.24**, because included components require this version even though some top-level build files declare a lower minimum.

The supplied test tooling requires **Python 3.10 or later**; Python 3.10 is not required to run the forecast model itself.

### Field storage

The model and coupled components make increased use of shared field-view and storage infrastructure.

Users maintaining developments involving field storage, alternative precision, threading, accelerators or coupled components should review these interfaces when porting modifications from 48r1.1.

## Migrating from OpenIFS 48r1.1

To migrate an existing experiment:

1. Start from the supplied OpenIFS 49r1 configuration and namelists.
2. Install the matching radiation and static data and **climate.v021** files for the required grid.
3. Use cycle-matched initial and boundary data.
4. Reapply experiment-specific namelist changes rather than copying complete 48r1.1 namelist groups.
5. Retain `NAMNUDGLH` where required by the supplied 3-D configuration.
6. Review SPP, wave, radiation, composition and SCM settings if these capabilities are used.
7. Configure a clean build using the supported dependency versions.
8. Run the supplied tests and a short experiment-specific comparison before restarting longer integrations.

Particular care is recommended for experiments with customised radiation, aerosols, land-surface input, stochastic physics, wave coupling, dynamics, atmospheric composition or SCM configurations.

## Validation

The generated OpenIFS package was compared with the corresponding IFS 49r1 source from which the standalone package was generated.

During package-generation validation, the test suite reported **19 passed, 0 failed and 2 skipped** at each validation stage. The same suite was repeated during package generation, so these results are not separate independent sets of tests.

The multi-grid advection and surface tests were skipped because saved reference norms were unavailable.

These tests check agreement between the generated OpenIFS package and the corresponding IFS source for the configurations exercised. They are not a numerical comparison between OpenIFS 48r1.1 and 49r1, and the skipped numerical paths were not validated.

Users migrating existing experiments should therefore perform experiment-specific validation.

## Scope and limitations

Some Cycle 49r1 changes affect optional or specialised code paths that are not exercised by the standard OpenIFS test configurations. Users developing against these interfaces should perform appropriate targeted testing.

These release notes focus on changes relevant to OpenIFS users and do not document every change in the underlying IFS Cycle 49r1 source.

## Provenance

OpenIFS 49r1 is extracted directly from ECMWF IFS Cycle 49r1, which was operational from 12 November 2024 to 12 May 2026, using the openifs-create workflow.

The OpenIFS 49r1 source is based on the ECMWF IFS commit from 6 May 2026, commit 94fdf33d62. The corresponding IFS source repository and the openifs-create workflow are not publicly accessible.

## References

1. ECMWF, *IFS Documentation CY49R1 – Part V: Ensemble Prediction System*, Chapter 1.  
   <https://www.ecmwf.int/sites/default/files/elibrary/112024/81627-ifs-documentation-cy49r1-part-v-ensemble-prediction-system.pdf>

2. Leutbecher, M., Lang, S., Lock, S.-J., Roberts, C. and Tsiringakis, A., *Improving the physical consistency of ensemble forecasts by using SPP in the IFS*, ECMWF Newsletter 181, 2024.  
   <https://www.ecmwf.int/en/elibrary/81619-improving-physical-consistency-ensemble-forecasts-using-spp-ifs>

3. ECMWF, *IFS Documentation CY49R1 – Part IV: Physical Processes*, Chapters 3 and 8.  
   <https://www.ecmwf.int/sites/default/files/elibrary/112024/81626-ifs-documentation-cy49r1-part-iv-physical-processes.pdf>

4. ECMWF, *Improved two-metre temperature forecasts in the 2024 upgrade*, ECMWF Newsletter 178, 2024.  
   <https://www.ecmwf.int/en/newsletter/178/earth-system-science/improved-two-metre-temperature-forecasts-2024-upgrade>

5. ECMWF, *An urban scheme for the IFS*, ECMWF Newsletter 175, 2023.  
   <https://www.ecmwf.int/en/newsletter/175/meteorology/urban-scheme-ifs>

6. ECMWF, *IFS Documentation CY49R1 – Part IV: Physical Processes*, Chapters 3, 6 and 7.  
   <https://www.ecmwf.int/sites/default/files/elibrary/112024/81626-ifs-documentation-cy49r1-part-iv-physical-processes.pdf>

7. ECMWF, *IFS upgrade improves near-surface wind and temperature forecasts*, ECMWF Newsletter 181, 2024.  
   <https://www.ecmwf.int/en/newsletter/181/earth-system-science/ifs-upgrade-improves-near-surface-wind-and-temperature>

8. ECMWF, *IFS Documentation CY49R1 – Part IV: Physical Processes*, Chapter 2, *Radiation*.  
   <https://www.ecmwf.int/sites/default/files/elibrary/112024/81626-ifs-documentation-cy49r1-part-iv-physical-processes.pdf>

9. ECMWF, *IFS Documentation CY49R1 – Part VIII: Atmospheric Composition*, Chapters 2, 3 and 5.  
   <https://www.ecmwf.int/en/elibrary/81630-ifs-documentation-cy49r1-part-viii-atmospheric-composition>

10. ECMWF, *IFS Documentation CY49R1 – Part IV: Physical Processes*, Chapter 9, *Methane oxidation*.  
    <https://www.ecmwf.int/sites/default/files/elibrary/112024/81626-ifs-documentation-cy49r1-part-iv-physical-processes.pdf>

11. ECMWF, *Major upgrade of CAMS forecasts of atmospheric composition*, ECMWF Newsletter 176, 2023.  
    <https://www.ecmwf.int/en/newsletter/176/news/major-upgrade-cams-forecasts-atmospheric-composition>

12. ECMWF, *IFS Documentation CY49R1 – Part VII: ECMWF Wave Model*, §3.2.3, §§5.1.1–5.1.2 and Chapter 7.  
    <https://www.ecmwf.int/sites/default/files/elibrary/112024/81629-ifs-documentation-cy49r1-part-vii-ecmwf-wave-model.pdf>

13. ECMWF, *Ocean-wave-related changes in the next model upgrade*, ECMWF Newsletter 179, 2024.  
    <https://www.ecmwf.int/en/newsletter/179/earth-system-science/ocean-wave-related-changes-next-model-upgrade>

14. ECMWF, *IFS Documentation CY49R1 – Part III: Dynamics and Numerical Procedures*, Chapter 3.  
    <https://www.ecmwf.int/sites/default/files/elibrary/112024/81625-ifs-documentation-cy49r1-part-iii-dynamics-and-numerical-procedures.pdf>

15. ECMWF OpenIFS, *Run a standard OpenIFS SCM case*.  
    <https://github.com/ecmwf-ifs/openifs/tree/main#run-a-standard-openifs-scm-case>

16. ECMWF, *An introduction to single-column modelling*.  
    <https://www.ecmwf.int/en/learning/training/introduction-single-column-modelling>
