.. _radiative_transfer:

Radiative Transfer
==================

Enzo has two options for radiation transport: an adaptive ray-tracing
method, and an implicit flux-limited diffusion solver that is coupled
to Enzo's internal chemistry and cooling solvers.  Both are described
in more detail below.


Adaptive Ray Tracing
--------------------

Enzo includes a photon-conserving radiative transfer algorithm that
is based on an adaptive ray-tracing method utilizing the HEALPix
pixelization of a sphere (`Abel & Wandelt 2002 <http://adsabs.harvard.edu/abs/2002MNRAS.330L..53A>`_). Photons are integrated
outward from sources using an adaptive timestepping scheme that
preserves accuracy in ionization fronts even in the optically-thin
limit. This has been coupled to the chemistry and cooling network to
provide ionization and heating rates on a cell-by-cell basis, and
has the ability to follow multiple radiation groups, as well as
capturing H-minus and H2-photodissociating radiation as well as
hydrogen and helium-ionizing radiation. The
method is described in detail in `Wise & Abel (2011)
<http://adsabs.harvard.edu/abs/2011MNRAS.414.3458W>`_, and a listing
of parameters can be found at :ref:`radiative_transfer_ray_tracing`.
      

Flux-Limited Diffusion
----------------------

A second option for radiative transfer is a moment-based method that
adds an additional field tracking the radiation energy density. This
field is evolved using the flux-limited diffusion method, which
transitions smoothly between streaming (optically thin) and opaque
limits and is coupled to an ionization network of either purely
hydrogen, or both hydrogen and helium. The resulting set of linear
equations is solved using the parallel `HYPRE framework <https://computation.llnl.gov/projects/hypre-scalable-linear-solvers-multigrid-methods>`_. Full details
on the Enzo implementation of this method can be found in
`Reynolds et al. (2009)
<http://adsabs.harvard.edu/abs/2009JCoPh.228.6833R>`_, and a listing
of parameters can be found at :ref:`radiative_transfer_fld`.


A Practical Comparison of Methods
---------------------------------

Both the adaptive ray-tracing and flux-limited diffusion methods work
in both unigrid and adaptive mesh simulations.  In general, the
adaptive ray-tracing method provides a more accurate solution for
point-based radiation sources (i.e., it captures radiation shadowing
more accurately), but the computational cost scales roughly with the
the number of sources.  The cost of the flux-limited diffusion solver, on
the other hand, has a cost that is independent of the number of
sources, which can make it more efficient for large-volume calculations.

Far-Ultraviolet (FUV) Transport & Photoelectric Heating
-------------------------------------------------------
*Source: cooling/PhotoelectricHeating.h, rt/DistributedSourceLET.C, rt/MorayDeviceKernels.h, Grid_AddH2DissociationFromSources.C*

When ``IndividualStarFUVHeating = 1``, Enzo tracks far-ultraviolet
(:math:`5.6\text{--}11.2\ \mathrm{eV}`) stellar radiation in ``FUV_FluxDensity``
(``FUVRate``) and computes spatially varying dust-grain photoelectric heating in
``Pe_heating_rate`` (``PeHeatingRate``, coupled directly into Enzo's single-source
CPU/GPU ``RateCoolKernels`` and Grackle without uniform ``PhotoelectricHeating``
double-counting) using `Wolfire et al. (2003)
<https://ui.adsabs.harvard.edu/abs/2003ApJ...587..278W>`_ and the
`Rémy-Ruyer et al. (2014)
<https://ui.adsabs.harvard.edu/abs/2014A%26A...563A..31R>`_ broken power-law
dust-to-gas ratio (:math:`D(Z_\odot = 0.014) = 1`):

* **Optically Thin Barnes-Hut LET Mode** (default, ``RadiativeTransferOpticallyThinFUV = 1``,
  also available when ``RadiativeTransfer = 0``): ``DistributedSourceLET`` carries
  an independent 4th multipole channel (``fuv_flux_r2`` and FUV luminosity-weighted
  center of mass ``com_fuv[3]``) with local cell dust self-shielding
  :math:`\exp(-1.33 \times 10^{-21}\,D(Z)\,n_{\mathrm{H}}\,\Delta x)`.
* **Moray Adaptive Ray-Tracing Mode** (``RadiativeTransfer = 1`` and
  ``RadiativeTransferOpticallyThinFUV = 0``): ``FUVPEHEATING`` (:math:`8.4\ \mathrm{eV}`)
  photon packages are attenuated along 3D Amanatides-Woo DDA segments by the
  microscopic dust absorption cross-section per H nucleon
  :math:`\sigma_{\mathrm{dust,FUV}} = 1.87 \times 10^{-21}\ \mathrm{cm}^2 \cdot D(Z)`
  and accumulated via Lucy's path-length estimator :math:`\Delta\ell / V_{\mathrm{cell}}`.

Following the conventions of `Emerick et al. (2019)
<https://ui.adsabs.harvard.edu/abs/2019MNRAS.482.1304E/abstract>`_, the two FUV
transport modes differ intentionally in three physical details:

#. **Spectral Coverage**: Optically-thin LET mode integrates only the dedicated
   :math:`5.6\text{--}11.2\ \mathrm{eV}` FUV band, whereas Moray ray-tracing mode
   also adds the unabsorbed :math:`11.2\text{--}13.6\ \mathrm{eV}` Lyman-Werner
   ray flux passing through each cell into ``FUVRate`` (as LW photons also
   contribute to dust-grain photoelectric emission).
#. **Dust Attenuation & Metagalactic Background**: Optically-thin LET mode adds
   the Haardt & Madau (2012) FUV background before applying the local cell-scale
   self-shielding factor
   :math:`\exp(-1.33 \times 10^{-21}\,D(Z)\,n_{\mathrm{H}}\,\Delta x)` inside
   ``ComputePhotoelectricHeatingRateCgs``. Moray ray-tracing mode integrates
   cumulative column optical depth :math:`\tau_{\mathrm{FUV}}` along each ray
   using :math:`\sigma_{\mathrm{dust,FUV}} = 1.87 \times 10^{-21}\ \mathrm{cm}^2`,
   omits local cell self-shielding to avoid double-attenuating stellar rays, and
   adds the isotropic HM2012 FUV background once per radiation step in
   ``Grid::FinalizeRadiationFields`` without column shielding.
#. **Photochemical Coupling & Habing Unit**: Optically-thin FUV mode additionally
   couples :math:`5.6\text{--}11.2\ \mathrm{eV}` stellar FUV photons to
   :math:`\mathrm{H}^-` photodetachment (``kphHM``) and :math:`\mathrm{H}_2^+`
   photodissociation (``kdissH2II``) when ``MultiSpecies > 1``, whereas Moray
   ``FUVPEHEATING`` rays update only ``FUVRate`` and ``PeHeatingRate``. In both modes,
   effective :math:`G_0` is normalized by the `Wolfire et al. (2003)
   <https://ui.adsabs.harvard.edu/abs/2003ApJ...587..278W>`_ Habing flux
   constant :math:`1.59 \times 10^{-3}\ \mathrm{erg\ s^{-1}\ cm^{-2}}` (so the
   solar-neighborhood Draine field corresponds to :math:`G_0 \approx 1.7`).
