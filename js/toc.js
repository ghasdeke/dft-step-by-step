/* written by build.py: the pages in order */
window.DFT_TOC = {
 "title": "Density functional theory step by step",
 "sections": {
  "1": "From Hartree–Fock theory to density functional theory",
  "2": "What the calculation takes over from Hartree–Fock theory",
  "3": "The exchange–correlation energy and the grid",
  "4": "A mathematical excursion: the functional derivative",
  "5": "The calculation step by step",
  "6": "A molecule: energy, forces and geometry",
  "7": "How functionals work",
  "8": "Implementing a functional",
  "9": "Functionals learned from data",
  "10": "Summary"
 },
 "pages": [
  {
   "file": "first-calculation.html",
   "sec": 1,
   "title": "A calculation to begin with"
  },
  {
   "file": "in-and-out.html",
   "sec": 1,
   "title": "What goes in and what comes out"
  },
  {
   "file": "orbitals.html",
   "sec": 1,
   "title": "Electrons in molecular orbitals"
  },
  {
   "file": "density.html",
   "sec": 1,
   "title": "The electron density"
  },
  {
   "file": "energy-parts.html",
   "sec": 1,
   "title": "The contributions to the energy"
  },
  {
   "file": "kinetic-attraction.html",
   "sec": 1,
   "title": "The kinetic energy and the attraction to the nuclei"
  },
  {
   "file": "coulomb-energy.html",
   "sec": 1,
   "title": "The repulsion between the electrons: the Coulomb energy"
  },
  {
   "file": "self-repulsion.html",
   "sec": 1,
   "title": "The self-repulsion contained in the Coulomb energy"
  },
  {
   "file": "coulomb-exchange.html",
   "sec": 1,
   "title": "The exchange energy"
  },
  {
   "file": "hartree-fock.html",
   "sec": 1,
   "title": "The Hartree–Fock energy"
  },
  {
   "file": "correlation.html",
   "sec": 1,
   "title": "What Hartree–Fock theory leaves out"
  },
  {
   "file": "one-term.html",
   "sec": 1,
   "title": "The idea of density functional theory"
  },
  {
   "file": "terms-compared.html",
   "sec": 1,
   "title": "The same atom, calculated both ways"
  },
  {
   "file": "functional.html",
   "sec": 1,
   "title": "What a functional is"
  },
  {
   "file": "lda-first.html",
   "sec": 1,
   "title": "A first density functional"
  },
  {
   "file": "ks-matrix.html",
   "sec": 1,
   "title": "From the energy to the orbitals"
  },
  {
   "file": "vxc-matrix.html",
   "sec": 1,
   "title": "The exchange–correlation matrix"
  },
  {
   "file": "plan.html",
   "sec": 1,
   "title": "The parts of the calculation"
  },
  {
   "file": "basis.html",
   "sec": 2,
   "title": "Basis functions"
  },
  {
   "file": "density-matrix.html",
   "sec": 2,
   "title": "The density matrix"
  },
  {
   "file": "overlap.html",
   "sec": 2,
   "title": "The number of electrons and the overlap matrix"
  },
  {
   "file": "one-electron.html",
   "sec": 2,
   "title": "One-electron integrals"
  },
  {
   "file": "two-electron.html",
   "sec": 2,
   "title": "The Coulomb energy and the two-electron integrals"
  },
  {
   "file": "coulomb.html",
   "sec": 2,
   "title": "The Coulomb matrix"
  },
  {
   "file": "hartree-potential.html",
   "sec": 2,
   "title": "The Hartree potential"
  },
  {
   "file": "exchange-matrix.html",
   "sec": 2,
   "title": "The exchange matrix of Hartree–Fock theory"
  },
  {
   "file": "lowest-energy.html",
   "sec": 2,
   "title": "The orbital of lowest energy"
  },
  {
   "file": "self-test-ingredients.html",
   "sec": 2,
   "title": "Self-test: integrals and the density matrix",
   "nofig": true
  },
  {
   "file": "xc-integral.html",
   "sec": 3,
   "title": "The exchange–correlation energy as an integral"
  },
  {
   "file": "no-formula.html",
   "sec": 3,
   "title": "Why this integral has no formula"
  },
  {
   "file": "quadrature.html",
   "sec": 3,
   "title": "Numerical integration: points and weights"
  },
  {
   "file": "radial-grid.html",
   "sec": 3,
   "title": "Where to place the points"
  },
  {
   "file": "sphere.html",
   "sec": 3,
   "title": "Points on a sphere"
  },
  {
   "file": "becke.html",
   "sec": 3,
   "title": "A molecule: one grid for each atom"
  },
  {
   "file": "becke-shares.html",
   "sec": 3,
   "title": "How the shares are constructed"
  },
  {
   "file": "molecular-grid.html",
   "sec": 3,
   "title": "The grid of the hydrogen molecule"
  },
  {
   "file": "grid-size.html",
   "sec": 3,
   "title": "How fine does the grid have to be?"
  },
  {
   "file": "self-test-grid.html",
   "sec": 3,
   "title": "Self-test: the grid",
   "nofig": true
  },
  {
   "file": "why-derivative.html",
   "sec": 4,
   "title": "Why the derivative of a functional is needed"
  },
  {
   "file": "many-variables.html",
   "sec": 4,
   "title": "On a grid, a functional is a function of many variables"
  },
  {
   "file": "partial-derivative.html",
   "sec": 4,
   "title": "The derivative with respect to the density at one point"
  },
  {
   "file": "functional-derivative.html",
   "sec": 4,
   "title": "The functional derivative"
  },
  {
   "file": "derivative-definition.html",
   "sec": 4,
   "title": "The definition without a grid"
  },
  {
   "file": "bump.html",
   "sec": 4,
   "title": "A test: a little more density at one place"
  },
  {
   "file": "derivative-method.html",
   "sec": 4,
   "title": "Calculating a functional derivative from the definition"
  },
  {
   "file": "potentials.html",
   "sec": 4,
   "title": "Three terms of the energy and their potentials"
  },
  {
   "file": "to-the-matrix.html",
   "sec": 4,
   "title": "From the potential to the matrix"
  },
  {
   "file": "energy-derivative.html",
   "sec": 4,
   "title": "The matrix F is the derivative of the energy"
  },
  {
   "file": "lowest-condition.html",
   "sec": 4,
   "title": "Why F C = S C ε gives the orbitals of lowest energy"
  },
  {
   "file": "ks-potential.html",
   "sec": 4,
   "title": "The Kohn–Sham potential"
  },
  {
   "file": "gradient-derivative.html",
   "sec": 4,
   "title": "Functionals that contain the gradient of the density"
  },
  {
   "file": "gradient-grid.html",
   "sec": 4,
   "title": "The term from the gradient, derived on a grid"
  },
  {
   "file": "gradient-test.html",
   "sec": 4,
   "title": "The formula in three dimensions, and its test"
  },
  {
   "file": "functional-delivers.html",
   "sec": 4,
   "title": "What the program needs from the functional"
  },
  {
   "file": "self-test-derivative.html",
   "sec": 4,
   "title": "Self-test: the functional derivative",
   "nofig": true
  },
  {
   "file": "example.html",
   "sec": 5,
   "title": "The example and the plan of the calculation"
  },
  {
   "file": "prepared-once.html",
   "sec": 5,
   "title": "What is prepared once"
  },
  {
   "file": "first-guess.html",
   "sec": 5,
   "title": "The first guess"
  },
  {
   "file": "step-density.html",
   "sec": 5,
   "title": "Step 1: the density at the grid points"
  },
  {
   "file": "step-xc.html",
   "sec": 5,
   "title": "Step 2: the functional at every point"
  },
  {
   "file": "step-vxc.html",
   "sec": 5,
   "title": "Step 3: from the grid points to the matrix"
  },
  {
   "file": "step-matrix.html",
   "sec": 5,
   "title": "Step 3, continued: the Coulomb matrix and the sum"
  },
  {
   "file": "step-energy.html",
   "sec": 5,
   "title": "Step 4: the energy"
  },
  {
   "file": "step-orbitals.html",
   "sec": 5,
   "title": "Step 5: new orbitals and the new density matrix"
  },
  {
   "file": "scf.html",
   "sec": 5,
   "title": "Repeat until nothing changes"
  },
  {
   "file": "scf-damping.html",
   "sec": 5,
   "title": "Damping the overshoot"
  },
  {
   "file": "program.html",
   "sec": 5,
   "title": "The whole calculation on one page",
   "nofig": true
  },
  {
   "file": "result.html",
   "sec": 5,
   "title": "The result: the energy of the helium atom"
  },
  {
   "file": "lda-error-helium.html",
   "sec": 5,
   "title": "Where the error of the LDA comes from"
  },
  {
   "file": "orbital-energy-sum.html",
   "sec": 5,
   "title": "The energy is not the sum of the orbital energies"
  },
  {
   "file": "ionization-energy.html",
   "sec": 5,
   "title": "The ionization energy and the orbital energy"
  },
  {
   "file": "real-programs.html",
   "sec": 5,
   "title": "What programs for larger molecules add",
   "nofig": true
  },
  {
   "file": "self-test-scf.html",
   "sec": 5,
   "title": "Self-test: the calculation",
   "nofig": true
  },
  {
   "file": "h2.html",
   "sec": 6,
   "title": "From the atom to a molecule"
  },
  {
   "file": "h2-curve.html",
   "sec": 6,
   "title": "The energy depends on the distance"
  },
  {
   "file": "h2-methods.html",
   "sec": 6,
   "title": "The curve with four methods"
  },
  {
   "file": "force.html",
   "sec": 6,
   "title": "The force on the nuclei"
  },
  {
   "file": "force-constant.html",
   "sec": 6,
   "title": "Bond length, force constant and vibration"
  },
  {
   "file": "two-gradients.html",
   "sec": 6,
   "title": "Two kinds of gradient"
  },
  {
   "file": "gradient-uses.html",
   "sec": 6,
   "title": "What the gradient of the energy is needed for"
  },
  {
   "file": "optimization.html",
   "sec": 6,
   "title": "Finding the geometry"
  },
  {
   "file": "analytic-gradient.html",
   "sec": 6,
   "title": "How the program obtains the force"
  },
  {
   "file": "gradient-orbitals.html",
   "sec": 6,
   "title": "Why the changed orbital is not needed"
  },
  {
   "file": "gradient-parts.html",
   "sec": 6,
   "title": "The parts of the force in numbers"
  },
  {
   "file": "self-test-forces.html",
   "sec": 6,
   "title": "Self-test: forces and geometry",
   "nofig": true
  },
  {
   "file": "xc-numbers.html",
   "sec": 7,
   "title": "What the functional has to achieve"
  },
  {
   "file": "uniform-gas.html",
   "sec": 7,
   "title": "The uniform electron gas"
  },
  {
   "file": "gas-energies.html",
   "sec": 7,
   "title": "Exchange and correlation in the uniform gas"
  },
  {
   "file": "lda.html",
   "sec": 7,
   "title": "The local density approximation"
  },
  {
   "file": "lda-test.html",
   "sec": 7,
   "title": "A test of the LDA: the exchange energy of an atom"
  },
  {
   "file": "lda-energies.html",
   "sec": 7,
   "title": "A test of the LDA: exchange and correlation energies"
  },
  {
   "file": "overbinding.html",
   "sec": 7,
   "title": "The LDA and the chemical bond"
  },
  {
   "file": "gga.html",
   "sec": 7,
   "title": "A second ingredient: the gradient of the density"
  },
  {
   "file": "reduced-gradient.html",
   "sec": 7,
   "title": "The reduced gradient"
  },
  {
   "file": "enhancement.html",
   "sec": 7,
   "title": "The enhancement factor"
  },
  {
   "file": "one-parameter.html",
   "sec": 7,
   "title": "A factor with one fitted parameter: B88"
  },
  {
   "file": "pbe-factor.html",
   "sec": 7,
   "title": "A factor from exact conditions: PBE"
  },
  {
   "file": "gga-results.html",
   "sec": 7,
   "title": "What the gradient achieves"
  },
  {
   "file": "meta-gga.html",
   "sec": 7,
   "title": "A third ingredient: the kinetic energy density"
  },
  {
   "file": "tau-w.html",
   "sec": 7,
   "title": "One orbital or several"
  },
  {
   "file": "alpha.html",
   "sec": 7,
   "title": "Three kinds of regions"
  },
  {
   "file": "self-interaction.html",
   "sec": 7,
   "title": "An electron that repels itself"
  },
  {
   "file": "self-interaction-potential.html",
   "sec": 7,
   "title": "The self-repulsion in the potential"
  },
  {
   "file": "delocalization.html",
   "sec": 7,
   "title": "Electrons that spread out too far"
  },
  {
   "file": "stretched.html",
   "sec": 7,
   "title": "A failure shared by all these functionals: the stretched bond"
  },
  {
   "file": "static-correlation.html",
   "sec": 7,
   "title": "Why the stretched bond goes wrong"
  },
  {
   "file": "stretched-dft.html",
   "sec": 7,
   "title": "The stretched bond in density functional theory"
  },
  {
   "file": "hybrid.html",
   "sec": 7,
   "title": "Hybrid functionals: a part of the exact exchange"
  },
  {
   "file": "range-separation.html",
   "sec": 7,
   "title": "Exact exchange that depends on the distance"
  },
  {
   "file": "dispersion.html",
   "sec": 7,
   "title": "What is still missing: dispersion"
  },
  {
   "file": "dispersion-correction.html",
   "sec": 7,
   "title": "A correction for dispersion"
  },
  {
   "file": "ladder.html",
   "sec": 7,
   "title": "The ladder of functionals"
  },
  {
   "file": "names.html",
   "sec": 7,
   "title": "Reading the name of a functional"
  },
  {
   "file": "accuracy.html",
   "sec": 7,
   "title": "How accurate are the functionals?"
  },
  {
   "file": "self-test-functionals.html",
   "sec": 7,
   "title": "Self-test: functionals",
   "nofig": true
  },
  {
   "file": "implement.html",
   "sec": 8,
   "title": "What it means to implement a functional"
  },
  {
   "file": "pbe-routine.html",
   "sec": 8,
   "title": "An example: the routine for the exchange functional of PBE"
  },
  {
   "file": "pbe-derivative-sigma.html",
   "sec": 8,
   "title": "Line 5: the derivative with respect to σ"
  },
  {
   "file": "pbe-derivative-rho.html",
   "sec": 8,
   "title": "Line 4: the derivative with respect to ρ"
  },
  {
   "file": "routine-kinds.html",
   "sec": 8,
   "title": "The routines of other functionals"
  },
  {
   "file": "derivatives-needed.html",
   "sec": 8,
   "title": "Which derivatives are needed"
  },
  {
   "file": "derivatives-obtained.html",
   "sec": 8,
   "title": "How the derivatives are obtained"
  },
  {
   "file": "autodiff-example.html",
   "sec": 8,
   "title": "Automatic differentiation: an example"
  },
  {
   "file": "routine-test.html",
   "sec": 8,
   "title": "Testing the routine"
  },
  {
   "file": "finite-differences.html",
   "sec": 8,
   "title": "Why the derivatives are not taken from differences"
  },
  {
   "file": "self-test-implement.html",
   "sec": 8,
   "title": "Self-test: implementing a functional",
   "nofig": true
  },
  {
   "file": "fitted-to-learned.html",
   "sec": 9,
   "title": "From one fitted parameter to many"
  },
  {
   "file": "neural-network.html",
   "sec": 9,
   "title": "What a neural network is"
  },
  {
   "file": "network-inputs.html",
   "sec": 9,
   "title": "A network with several inputs"
  },
  {
   "file": "network-functional.html",
   "sec": 9,
   "title": "A neural network as a functional"
  },
  {
   "file": "training.html",
   "sec": 9,
   "title": "How a functional is trained"
  },
  {
   "file": "training-example.html",
   "sec": 9,
   "title": "Training: a small example"
  },
  {
   "file": "two-derivatives.html",
   "sec": 9,
   "title": "Two kinds of derivative"
  },
  {
   "file": "training-difficulties.html",
   "sec": 9,
   "title": "What makes the training of a functional difficult"
  },
  {
   "file": "dm21.html",
   "sec": 9,
   "title": "A first example: DM21"
  },
  {
   "file": "skala.html",
   "sec": 9,
   "title": "A recent example: Skala"
  },
  {
   "file": "skala-nonlocal.html",
   "sec": 9,
   "title": "Skala: information from the surroundings"
  },
  {
   "file": "skala-form.html",
   "sec": 9,
   "title": "Skala: from the factor to the energy"
  },
  {
   "file": "skala-bound.html",
   "sec": 9,
   "title": "Skala: a factor between 0 and 2"
  },
  {
   "file": "skala-training.html",
   "sec": 9,
   "title": "Skala: the training"
  },
  {
   "file": "skala-results.html",
   "sec": 9,
   "title": "Skala: accuracy and cost"
  },
  {
   "file": "learned-limits.html",
   "sec": 9,
   "title": "Learned functionals: the range of validity"
  },
  {
   "file": "learned-conditions.html",
   "sec": 9,
   "title": "Learned functionals: exact conditions"
  },
  {
   "file": "learned-smoothness.html",
   "sec": 9,
   "title": "Learned functionals: smoothness"
  },
  {
   "file": "learned-versions.html",
   "sec": 9,
   "title": "Learned functionals: versions and independent tests"
  },
  {
   "file": "self-test-learned.html",
   "sec": 9,
   "title": "Self-test: functionals learned from data",
   "nofig": true
  },
  {
   "file": "summary.html",
   "sec": 10,
   "title": "The calculation at a glance"
  },
  {
   "file": "answers.html",
   "sec": 10,
   "title": "The questions of the start page: the calculation",
   "nofig": true
  },
  {
   "file": "answers-functionals.html",
   "sec": 10,
   "title": "The questions of the start page: forces and functionals",
   "nofig": true
  },
  {
   "file": "questions.html",
   "sec": 10,
   "title": "Questions that often come up: the theory",
   "nofig": true
  },
  {
   "file": "questions-practice.html",
   "sec": 10,
   "title": "Questions that often come up: practice",
   "nofig": true
  },
  {
   "file": "sources.html",
   "sec": 10,
   "title": "Sources and further reading",
   "nofig": true
  }
 ]
};
