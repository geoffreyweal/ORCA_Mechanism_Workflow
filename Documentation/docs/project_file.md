# project.yaml reference

A project is a folder with a `project.yaml` file and a `species/` folder. mechflow finds `project.yaml` in
the current folder or the nearest folder above it, so commands work from anywhere inside the project.
`-p FOLDER` points at another project.

```
my_reaction/
    project.yaml
    species/           your xyz files
    calcs/             written by mechflow: one folder per species and per step
    results/           written by 'mechflow collect'
    maps/              written by 'mechflow map'
    overview.md        written by 'mechflow validate'
```

Every setting has a default (the ORCA Mechanism Procedure templates, with chloroform as the solvent), so
a project only needs to list what it changes. `mechflow init` writes all of them out with comments.

## project

```yaml
project:
  name: epoxide_MeOH       # used in Slurm job names (default: the folder name)
  title: Propylene oxide + methanol, acid catalysed   # shown in overview.md, results and maps
  atom_numbering: 0        # 0: atoms counted from 0 as in ORCA inputs; 1: from 1 (Avogadro, GaussView)
  bond_tolerance: 1.25     # two atoms are bonded if closer than 1.25 x the sum of their covalent radii
```

## orca

```yaml
orca:
  method: "!B3LYP DEF2-TZVP D3BJ"
  keywords:
    opt:   "!OPT FREQ TightOPT TightSCF defgrid2"          # Step 1 and Step 4B
    scan:  "!OPT NormalOPT TightSCF defgrid2 # Try TightOPT if you have convergence problems."
    optts: "!OptTS NumFreq TightOPT TightSCF defgrid2"     # Step 3
    irc:   "!IRC TightSCF defgrid2"                         # Step 4A
  scf_block: |
    %SCF
        MaxIter 2000
        DIISMaxEq 5
        directresetfreq 15
    END
  solvent_block: |
    # Solvent: chloroform (CHCl3), dielectric constant 4.81 and refractive index 1.4459 (20 C).
    %CPCM EPSILON 4.81 REFRAC 1.4459 END
  blocks:                  # extra blocks for one kind of job: opt, scan, optts or irc
    optts: |
      %GEOM
          Calc_Hess true
          NumHess true
          Recalc_Hess 1
      END
    irc: |
      %IRC
          MaxIter 2000
          InitHess calc_numfreq
          Direction both
          TolMAXG 2.e-3
          TolRMSG 5.e-4
          PrintLevel 1
      END
  scan_maxiter: 200        # "MaxIter 200" in the SCAN %GEOM block; null to leave it out
```

Every input is: the `method` line, the keyword line for that kind of job, `scf_block`, `solvent_block`,
`%PAL NPROCS`, `%maxcore`, the SCAN block (SCANs only), the `blocks` entry for that kind of job, and
`* xyzfile charge mult file`. That is the layout of the procedure's templates.

!!! warning "Use the same settings for every calculation"
    Energies can only be compared if every job used the same method, basis set and solvent. Decide on
    these before the first job runs. Inputs already written are never changed automatically; use
    `mechflow next --refresh` to rewrite prepared jobs that have not been submitted yet.

!!! note "Comments in ORCA inputs"
    ORCA reads `#` as the start of a comment and a second `#` on the same line as its end, so keep to one
    `#` per line. `mechflow validate` warns about lines with two.

Other solvents: change the dielectric constant and refractive index, or use ORCA's names, e.g.
`solvent_block: "%CPCM SMD true SMDSOLVENT \"WATER\" END"`, or `CPCM(Water)` on the method line with
`solvent_block: ""`.

## single_point

An optional single point (SP) at a higher level on every optimised species and transition state, used by
`collect` as G = E(SP) + [G - E(el)] of the DFT frequency job (see [Energies](energies.md#higher-level-single-points-optional)).

```yaml
single_point:
  enabled: true
  auto: false          # false: only 'mechflow sp' runs them; true: 'next' writes each as soon as it can
  method: "!DLPNO-CCSD(T) def2-TZVPP def2-TZVPP/C TightPNO"
  keywords: "!RIJCOSX def2/J TightSCF defgrid2"
  block: ""            # extra input, e.g. a %MDCI block
  complexes: false     # true: species of more than one molecule (complexes) get one too; they need none,
                       # as a state's energy is the sum of its molecules'

stage_overrides:
  sp: {maxcore: 4000, mem_per_cpu: 5000MB}     # DLPNO-CCSD(T) needs more memory per core
```

The single points use the same `scf_block` and `solvent_block` as the DFT jobs, so the solvent model is the same.
Their resources are those of the job kind `sp` (`stage_overrides.sp`). Off by default.

## calculate

Steps to leave out of the calculations, for example those that make or use an intermediate that turned out not to
exist:

```yaml
calculate:
  skip_steps: [S10, S1, S12a, S12b]     # IDs (S12 = S12a and S12b) or ranges (S8-S9)
```

`mechflow next`, `submit`, `sp` and `reset` (and so the [chain](cluster.md#jobs-that-start-the-next-ones-chain))
leave these steps alone unless you name them (`--step S10`); `mechflow status` lists them as skipped. Their species
are still optimised, and `collect` still reports the mechanisms that use them (as incomplete).

## imaginary

What to do about an optimisation that finished with imaginary frequencies it should not have: a species or a Step 4B
end with any, or an OptTS with more than one. Such a structure is a saddle point, often with a methyl or phenyl group
stuck eclipsed. `mechflow reset --imaginary` restarts it from its last geometry pushed along the mode(s), read from
`orca.hess` (a TS keeps its largest mode, the reaction's). With `auto: true`, `mechflow next`, and so the
[chain](cluster.md#jobs-that-start-the-next-ones-chain), does this by itself:

```yaml
imaginary:
  auto: true          # 'mechflow next' restarts them by itself (default false: you run 'mechflow reset --imaginary')
  max_pushes: 2       # at most this many times per job; after that it waits for you
  amplitude: 0.3      # Angstrom: how far the atom that moves most in the mode(s) is pushed
```

A very small imaginary frequency (a few cm⁻¹) that comes back after a push is usually numerical noise of the
integration grid.

## complexes

A complex is a species of more than one molecule, for example a substrate hydrogen-bonded to an acid, from which a
proton-transfer SCAN starts. By default every complex gets its own Step 1 optimisation, as every species does in the
procedure. With

```yaml
complexes:
  optimise: false
```

a complex that is only the start of a SCAN gets no Step 1. When its SCAN starts, mechflow builds it from the
optimised structures (Step 1) of its molecules. Each molecule keeps its optimised shape exactly:

1. it is fitted onto the place the complex's xyz file has it, weighted towards its atoms near the other molecules;
2. then the molecules are moved and turned as wholes (the largest stays put) until the contacts you drew are as long
   as drawn, and no other atoms of different molecules are closer than 0.75 × the sum of their van der Waals radii
   (1.7 Å for a polar H and an N, O or S). The contacts are the hydrogen bonds between the molecules (a polar H ...
   N/O/S up to 2.6 Å), any pair drawn closer than that minimum (e.g. the H of an acid over a carbon it will
   protonate), or else the closest pair.

Step 2 matters when an optimised molecule has another shape than the one drawn in the complex: a phenyl ring
turned another way, a ring flipped, an OH pointing elsewhere. Fitted on its own, such a molecule can land on top of
the other one. If the optimised shapes cannot make every drawn contact at once, the contacts come out a little
longer than drawn rather than atoms too close. Nothing is optimised: the first SCAN point relaxes the whole complex
anyway, and no state needs the complex's energy (a state's energy is the sum of its molecules').

No SCAN starts from a complex whose molecules still come out too close: closer than 0.8 × that minimum (e.g. two H
atoms closer than 1.44 Å), or close enough to count as bonded. `mechflow status` then shows the step as waiting,
names the two atoms and says how far apart they should be; draw the molecules further apart in the complex's xyz
file. (The SCAN points themselves cannot overlap: each is optimised with only the scanned distance held.)

- Each molecule of the complex must be a species of its own, with its atoms listed in the same order in both xyz
  files (the molecules themselves can come in any order). `mechflow validate` lists how each complex is built.
- `start_built_from_molecules.txt` in the SCAN folder says how far each molecule moved, how long the drawn contacts came out
  and the closest contact.
- A complex that a mechanism has as a state still gets its own Step 1, as its energy is needed.
- Step 1 jobs of complexes written before the setting was changed are not used or submitted any more; `mechflow
  status` gives the `scancel` line for any still in Slurm.
- A built complex has no energy of its own, so `steps.csv` gives no barrier from the SCAN start for its steps.
- The end of a step is treated the same way: an IRC end point of more than one molecule (e.g. X···H–A, or XH⁺···A⁻)
  gets no Step 4B optimisation. The step is checked from that IRC end point as it is (the scanned pair bonded at one
  end only, and the two ends are the two sides of the reaction); an end of one molecule is still optimised.

## neb

```yaml
neb:
  enabled: true
  ends: "neb/{step}_{side}.xyz"   # the two ends of each step: neb/S5a_left.xyz and neb/S5a_right.xyz
  images: 8                       # NImages: the images between the two ends (ORCA's default 8)
  ts: "neb/{step}_ts.xyz"         # optional: a TS guess for a step (only where the file is there)
  path: "neb/{step}_path.allxyz"  # optional: a starting path for a step, every image (only where the file is there)
  block: |                        # more lines for the %NEB block
    Interpolation IDPP
```

Step 2 of every step is then an NEB-CI (the procedure's Step 2Bb) instead of the SCAN. Each step needs its two ends
as xyz files: the left and the right side of its reaction, with the **same atoms in the same order**, each made of
the optimised (Step 1) structures of the molecules of that side, placed where they react. mechflow does not make
them: they need a chemist's eye (which face a nucleophile comes from, which hydrogen bond a proton moves along, which
conformer), so make them with a script or by hand, and look at them (and at an interpolated path between them)
before the NEB runs. `mechflow validate` says for how many steps both end files are there.

- An end of one molecule is used as it is (it must be that molecule's optimised structure), unless its file's comment
  line says `optimise first`: then it is optimised like an end of several molecules. Use that for a conformer set up
  for the reaction (e.g. the open form of a ring closure with the nucleophile already pointing at the carbon) rather
  than the molecule's own Step 1 conformer.
- An end of more than one molecule (e.g. X···H–A, or a leaving water next to the cation it left) is optimised first
  (`Step2Bb_Ends/Left`, `Right`; job kind `nebend`, `orca.keywords.nebend`). If its bonds change there (a proton
  went back, the water added again), the step stops (CHECK): look at it, then `mechflow accept S5` or place the
  molecules differently.
- Such an end can keep some distances while it is optimised, so that its molecules stay where they react (they do
  not slide apart, swap hydrogen bonds or pass a proton on): a file next to the end file with `.constraints` for
  `.xyz` (e.g. `neb/S5_left.constraints`), one per line in ORCA's numbering (from 0): `B i j` (a distance),
  `A i j k` (an angle) or `D i j k l` (a dihedral), held at its value in the end file or at a value given after the
  atoms; `#` starts a comment, copied into the input. mechflow writes them into the end's optimisation as
  `%GEOM Constraints`. Typically the bonds the step makes or breaks between the molecules, and a hydrogen bond that
  holds a molecule to the others. The file is not part of the approved start (the end files are); `mechflow next
  --refresh` takes it again for an end job that is written but not yet submitted.

  ```text
  # S5 left end
  B 12 44     # O12...H44, the proton the acid gives
  B 0 61 3.2  # C0...O61, the water held at 3.2 A
  ```
- The NEB-CI (`Step2Bb_NEB`, job kind `neb`, `orca.keywords.neb`: `!NEB-CI` by default) runs from the left end to the
  right end (`NEB_END_XYZFILE`), and its climbing image is the TS guess for the OptTS. `mechflow next S5 --image 12
  --force` takes another image of the path instead.
- A step's `scan:` settings are still used for its checks (the pair bonded at one end only in Step 4B).
- A step whose TS guess file (`neb.ts`) is there starts its NEB through it (`NEB_TS_XYZFILE`): ORCA interpolates
  from the left end to the TS guess and on to the right end, then optimises every image, the TS guess too, so it
  does not have to be accurate. It must have the ends' atoms in the same order (otherwise the step stops at CHECK).
  An approved start also covers this file. A restart from the last path (`mechflow reset S5 --stage NEB`) does not
  use it.
- A step whose starting path file (`neb.path`, an ORCA `.allxyz`: xyz frames with a `>` line between them) is there
  starts its NEB from it (`Restart_ALLXYZFile`), e.g. the points of a SCAN interpolated to the images wanted. The file
  holds every image, the two ends included, each with the ends' atoms in the same order (otherwise the step stops at
  CHECK). The NEB gets as many images as the file holds between its ends (`NImages`), whatever `images` or
  `neb_images` say; its first and last frames are replaced by the ends the NEB uses (after their optimisation, for an
  end of more than one molecule). A TS guess is then not used. An approved start also covers this file. A reset of an
  NEB that stopped before it wrote a path of its own starts from the starting path again; one that wrote a path runs
  on from that.
- A step can have its own number of images: `neb_images: 100` in its entry in `steps:` (e.g. a long path, or one
  where two protons move). An NEB already written keeps its count: `mechflow reset S5 --stage NEB --from-scratch`,
  then `mechflow next`, writes it again.
- A step can choose its Step 2 itself: `step2: scan` in its entry in `steps:` runs a SCAN although `neb.enabled` is
  on, and `step2: neb` runs an NEB-CI although it is off (e.g. the steps a chemist found a good SCAN start for). The
  other route's folders of that step are left alone. A SCAN step's start approval needs no end files.

## approval

```yaml
approval:
  enabled: true
  start: []      # steps whose Step 2 start you have approved (or 'mechflow approve S5 --start')
  guess: []      # steps whose TS guess you have approved (or 'mechflow approve S5 --guess')
```

A chemist in the loop: with `enabled: true`, Step 2 of a step (its SCAN, or its NEB with the end optimisations) waits
until you approve where it starts from, and its OptTS waits until you approve the TS guess (the SCAN maximum, or the
NEB's climbing image). Steps 1, 3 and 4 go on by themselves. `mechflow status` shows the steps that wait as `approve`.
`mechflow approve S5 --start` (or `--guess`) writes `approved_start.txt` (or `approved_guess.txt`) in the step's
folder, with who and when (`--note` adds a note, `--undo` takes it back); steps listed here count as approved too.
An approved NEB start holds only while the step's end files stay as they were; a reset of the SCAN, the NEB or its
ends takes back the approval of the TS guess.

## resources, slurm and stage_overrides

```yaml
resources:
  nprocs: 32               # %PAL NPROCS and #SBATCH --ntasks
  maxcore: 2000            # %maxcore (MB per core)

slurm:
  orca_module: ORCA/6.1.0-f.0-OpenMPI-4.1.5
  partition: genoa,milan
  time: "3-00:00"
  mem_per_cpu: 2000MB
  module_purge: true                     # 'module purge' just before the ORCA module is loaded
  print_binding: false                   # print each task's cores and the node's NUMA domains before ORCA starts
  extra_sbatch: ["#SBATCH --account=nesi12345"]
  extra_lines: ["export OMP_PROC_BIND=true"]   # shell lines run after the module is loaded, before ORCA

stage_overrides:                         # different settings for one kind of job
  optts: {time: "7-00:00", nprocs: 64}
  opt:   {time: "1-00:00"}
  sp:    {maxcore: 4000, mem_per_cpu: 5000MB}   # the single points (single_point)
```

Individual species (in `species:`) and steps (`resources:` in a step) can override these too. Their own settings
come after `stage_overrides`, except for the single points: there `stage_overrides.sp` comes last, so a
small step given less memory for its DFT jobs keeps the memory its single point needs.

## scan

```yaml
scan:
  step: 0.02               # distance between SCAN points, Angstrom
  stretch_to: 3.2          # final distance when a step gives no 'to' and the bond is stretched
```

## species, steps, mechanisms

See [Species](species.md), [Steps](steps.md) and [Mechanisms](mechanisms.md).

```yaml
species:
  R1: hydrogen cyanide
  P1: {name: hydrogen isocyanide, charge: 0, mult: 1}

steps:
  S1:
    name: 1,2-hydrogen shift
    reaction: R1 -> P1
    scan: {from: R1, atoms: [2, 1], to: 1.00}

mechanisms:
  M1:
    name: 1,2-hydrogen shift
    path: [R1, S1, P1]
    product: P1              # optional: product label for comparisons (default: last species of the path)
    # reference: 2 R1        # optional: the mechanism's own reference state (default: energies.reference)
```

A mechanism may also have a `family` (see [Mechanisms](mechanisms.md)). `reference` is for a route that needs
more molecules than `energies.reference`, such as a second molecule of a reactant; see
[A mechanism's own reference](mechanisms.md#a-mechanisms-own-reference).

## energies

```yaml
energies:
  reference: R1 + R2 + C1          # G = 0 (default: every R species once)
  balance_with: [C1, C2]           # species that may be added to balance a state
  temperature: 298.15              # K, for the product ratios
  units: kJ/mol                    # or kcal/mol
  standard_state: 1 atm            # ORCA's values; "1 M" adds RT ln(24.5) = 7.9 kJ/mol per molecule
  proton_transfers: auto           # proton transfers without a barrier: auto, path or steps
```

See [Energies and selectivity](energies.md), and [Proton transfers without a barrier](energies.md#proton-transfers-without-a-barrier)
for `proton_transfers`.
