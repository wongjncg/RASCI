# RASCI

Code for running Restricted Active Space Configuration Interaction (RASCI) in MATLAB.

In RASCI, the spatial orbitals in the active space are partitioned into 3 subspaces: RAS1, CAS & RAS2.
- RAS1 consists of $m_{\text{RAS1}}$ doubly-occupied orbitals up to $n_{h,\text{max}}$ holes.
- RAS2 consists of $m_{\text{RAS2}}$ unoccupied orbitals up to $n_{e,\text{max}}$ electrons.
- CAS consists of $n_{e,\text{CAS}}$ electrons separated into ($\alpha$, $\beta$) spins without restriction on electron occupancy (localized full CI treatment).

From these conditions, generate the set of Slater determinants. In addition, the size of RASCI determinants can be reduced further by restricting the sum of RAS1 holes and RAS2 electrons ($n_h+n_e$) up to $N_{\text{ord}}$. For example, if $n_{h,\text{max}}=2$ and $n_{e,\text{max}}=2$, $N_{\text{ord}}=2$ allows the following excitations: $1h, 1e, 2h, 2e, 1h+1e$. 

The 1-electron and 2-electron integrals are read and parsed from FCIDUMP file. Calculation conditions for FCIDUMP:
- real orbitals (8-fold permutational symmetry)
- spin-restricted spatial orbitals (integrals shared by both $\alpha$ and $\beta$)
- no symmetry (C1 point group)

Otherwise, the RASCI code will crash or give incorrect results. The Hamiltonian matrix is constructed from the integrals and then diagonalized to get the eigenvalues and eigenvectors for the lowest few states.

Postprocessing functions read output of RASCI calculation to generate:
- Dyson orbitals (require RASCI calculation of N electron system, and N-1/N+1 electron system)
- natural orbitals 
- transition densities

The orbitals and densities are outputted in terms of LCAOs and canonical orbitals. Refer to '/gen_orbital_ORCA_molden' repository for tools to extract LCAO coefficients from MOLDEN file, and how to generate 3D plots using `gen_MO.m` and `gen_dens.m`.

Input/Output variables are stored in a single structure array. See `run_template.m` for example on how to setup and run the code.

## Input variables
For RASCI calculation:
- **prefix**: string attached to structure array, and front of output filename for calculation workflow
- **norb**: number of orbitals in the 3 active subspaces $[n_{\text{RAS1}},n_{\text{CAS}},n_{\text{RAS2}}]$
- **nelec_CAS**: number of electrons in CAS for each spin $[n_{\alpha},n_{\beta}]$
- **maxH**: maximum number of holes $n_{h,\text{max}}$ in RAS1
- **maxE**: maximum number of electrons $n_{e,\text{max}}$ in RAS2
- **nstate**: number of lowest energy states to output
- **fcifile**: string for FCIDUMP filename
- **Nord**: truncate determinants of ($n_h+n_e$) up to $N_{\text{ord}}$. Only used if 'flag_truncate' is enabled.
- **flag_truncate**: Boolean flag for truncation scheme
- **flag_save**: Boolean flag to save output of RASCI calculation as `.mat` file
- **flag_sparse**: Boolean flag to output off-diagonal Hamiltonian matrix elements as $[i,j,H(i,j)]$ array
- **flag_truncate**: Boolean flag to debug Hamiltonian matrix. **Note: Slows down calculation speed!**

For postprocessing
- **prefix**: string attached to structure array, and from of output filename
- **stateI**: (initial) state to calculate
- **stateF**: final state to calculate (used for transition 1-RDM)
- **lcaofile**: string for LCAO coefficient filename
- **flag_save**: Boolean flag to output LCAO `.dat` file (except for transition 1-RDM in MO basis)

## Output variables
From RASCI calculation:
- **en**: total & relative energies (ascending order in eV)
- **state**: Slater determinant info (including weights, coeffs in descending order of weights)
- **eigenvec**: eigenvectors (in order of RAS binary strings)
- **string_ab**: basis set of RAS binary strings
- **spin_info**: spin multiplicity info
- **set_info**: info on RAS binary string subtotal for all $[n_h,n_e]$ sets of alpha-beta spin pairs
- **infostring**: string denoting RASCI calculation info attached to output filename
- **debug_out**: debug info of Hamiltonian matrix elements (non-empty if 'flag_debug' is enabled)
- **param**: metadata of RASCI input variables & parameters
- **data**: metadata of calculation date & time
