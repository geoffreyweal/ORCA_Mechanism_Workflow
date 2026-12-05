"""Step 2 by NEB-CI (neb.enabled) and a chemist in the loop (approval.enabled)."""
import os

import fake_orca
from mechflow import chem
from mechflow.cli import main
from mechflow.neb import parse_neb
from mechflow.orca import job_state
from mechflow.project import Project
from mechflow.workflow import step_progress
from test_complexes import HCN, WATER_IN_C9, add_complex, write, xyz


def run(root, *args):
    return main(["-p", root] + list(args))


def settings(root, neb=True, approval=True, images=4):
    y = os.path.join(root, "project.yaml")
    text = open(y).read()
    if neb:
        text += "\nneb:\n  enabled: true\n  images: %d\n" % images
    if approval:
        text += "\napproval:\n  enabled: true\n"
    write(y, text)


def hcn_ends(root):
    """the two ends of S1 (HCN -> HNC): R1 and P1 as they are, same atoms in the same order"""
    os.makedirs(os.path.join(root, "neb"), exist_ok=True)
    for side, sid in (("left", "R1"), ("right", "P1")):
        mol = chem.read_xyz(os.path.join(root, "species", sid + ".xyz"))
        chem.write_xyz(os.path.join(root, "neb", "S1_%s.xyz" % side), mol, "S1 %s end" % side)


def progress(root, sid):
    p = Project.load(root)
    return step_progress(p, p.steps[sid])


def test_neb_route_waits_for_the_chemist(hcn, fake_sbatch, capsys):
    settings(hcn)
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)                                   # Step 1 of R1 and P1
    stage, detail, action = progress(hcn, "S1")
    assert stage == "waiting" and "no NEB end file neb/S1_left.xyz" in detail
    hcn_ends(hcn)
    stage, detail, action = progress(hcn, "S1")
    assert stage == "approve" and "--start" in detail and action is None
    run(hcn, "next", "--no-squeue")
    assert job_state(os.path.join(hcn, "calcs/Steps/S1/Step2Bb_NEB")) == "absent"          # nothing without approval
    run(hcn, "status", "--no-squeue")
    assert "1 step(s) wait for you" in capsys.readouterr().out
    run(hcn, "approve", "S1", "--start", "--note", "looked fine", "--no-squeue")
    assert "approved the start" in capsys.readouterr().out
    assert "looked fine" in open(os.path.join(hcn, "calcs/Steps/S1/approved_start.txt")).read()
    stage, detail, action = progress(hcn, "S1")
    assert (stage, action) == ("NEB", "prepare_neb") and "left as given, right as given" in detail
    run(hcn, "next", "--no-squeue")
    inp = open(os.path.join(hcn, "calcs/Steps/S1/Step2Bb_NEB/orca.inp")).read()
    assert "!NEB-CI" in inp and '%NEB\n    NEB_END_XYZFILE "right_end.xyz"\n    NImages 4' in inp and "Interpolation IDPP" in inp
    assert "* xyzfile 0 1 left_end.xyz" in inp
    run(hcn, "submit", "--no-squeue")
    assert "Step2Bb_NEB" in capsys.readouterr().out
    fake_orca.finish_ready_jobs(hcn)                                   # the NEB
    r = parse_neb(os.path.join(hcn, "calcs/Steps/S1/Step2Bb_NEB/output.out"))
    assert r["converged"] and r["ci"] == 2 and len(r["path"]) == 6
    stage, detail, action = progress(hcn, "S1")
    assert stage == "approve" and "--guess" in detail and "climbing image 2 of 5" in detail
    run(hcn, "next", "--no-squeue")
    assert job_state(os.path.join(hcn, "calcs/Steps/S1/Step3_Opt_TS")) == "absent"         # the chemist decides first
    run(hcn, "approve", "S1", "--guess", "--no-squeue")
    run(hcn, "next", "--no-squeue")
    t3 = os.path.join(hcn, "calcs/Steps/S1/Step3_Opt_TS")
    assert job_state(t3) == "ready" and "climbing image" in open(os.path.join(t3, "TS_guess_from_NEB.txt")).read()
    ci = chem.read_xyz(os.path.join(hcn, "calcs/Steps/S1/Step2Bb_NEB/orca_NEB-CI_converged.xyz"))
    assert chem.rmsd(chem.read_xyz(os.path.join(t3, "NEB_TS_guess.xyz")).coords, ci.coords) < 1e-6
    # then on by itself: OptTS -> IRC -> Step 4B
    fake_orca.finish_ready_jobs(hcn)
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)
    assert progress(hcn, "S1")[0] == "DONE"


def test_an_approved_start_holds_only_for_the_ends_it_was_given_for(hcn, capsys):
    settings(hcn)
    hcn_ends(hcn)
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)
    run(hcn, "approve", "S1", "--start", "--no-squeue")
    assert progress(hcn, "S1")[0] == "NEB"
    with open(os.path.join(hcn, "neb", "S1_right.xyz"), "a") as fh:
        fh.write("\n")                                                  # the end file changed
    stage, detail, _ = progress(hcn, "S1")
    assert stage == "approve" and "the end files changed after you approved them" in detail
    run(hcn, "approve", "S1", "--start", "--undo", "--no-squeue")
    assert not os.path.exists(os.path.join(hcn, "calcs/Steps/S1/approved_start.txt"))


def test_approvals_listed_in_project_yaml_and_none_needed_without_approval(hcn):
    settings(hcn, approval=False)
    hcn_ends(hcn)
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)
    assert progress(hcn, "S1")[:3:2] == ("NEB", "prepare_neb")         # approval.enabled false: straight on
    y = os.path.join(hcn, "project.yaml")
    write(y, open(y).read() + "\napproval:\n  enabled: true\n  start: [S1]\n")
    assert progress(hcn, "S1")[0] == "NEB"


def test_neb_ends_of_two_molecules_are_optimised_first(hcn, capsys):
    add_complex(hcn)                                                    # S2: R1 + W -> P5 + P6 (HCN + water -> CN- + H3O+)
    settings(hcn, approval=False)
    hcn_ends(hcn)
    left = HCN + WATER_IN_C9
    right = [HCN[0], HCN[1], ("H", (-2.05, 0.36, 0.0))] + WATER_IN_C9   # the proton on the water: CN- ... H3O+
    write(os.path.join(hcn, "neb", "S2_left.xyz"), xyz(left, "S2 left"))
    write(os.path.join(hcn, "neb", "S2_right.xyz"), xyz(right, "S2 right"))
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)                                   # Step 1
    stage, detail, action = progress(hcn, "S2")
    assert (stage, action) == ("NEB ends", "prepare_neb_ends") and \
        detail == "optimised first: left (more than one molecule), right (more than one molecule)"
    run(hcn, "next", "--no-squeue")
    ends = os.path.join(hcn, "calcs/Steps/S2/Step2Bb_Ends")
    assert "!OPT TightOPT" in open(os.path.join(ends, "Left", "orca.inp")).read()
    assert job_state(os.path.join(ends, "Right")) == "ready"
    fake_orca.finish_ready_jobs(hcn)                                   # the two end optimisations
    # the right end fell back (the proton went back to the carbon): the step waits
    moved = [HCN[0], HCN[1], ("H", (-1.06, 0.19, 0.0))] + WATER_IN_C9
    write(os.path.join(ends, "Right", "orca.xyz"), xyz(moved, "Coordinates from ORCA-job orca"))
    stage, detail, action = progress(hcn, "S2")
    assert stage == "CHECK" and "the right end changed during its optimisation" in detail and "mechflow accept S2" in detail
    run(hcn, "accept", "S2")
    assert "the optimised NEB ends of S2" in capsys.readouterr().out
    stage, detail, action = progress(hcn, "S2")
    assert (stage, action) == ("NEB", "prepare_neb") and "left optimised, right optimised" in detail
    run(hcn, "next", "--no-squeue")
    nd = os.path.join(hcn, "calcs/Steps/S2/Step2Bb_NEB")
    assert chem.rmsd(chem.read_xyz(os.path.join(nd, "left_end.xyz")).coords,
                     chem.read_xyz(os.path.join(ends, "Left", "orca.xyz")).coords) < 1e-6


def test_neb_ends_must_be_the_two_sides(hcn):
    settings(hcn, approval=False)
    hcn_ends(hcn)
    os.replace(os.path.join(hcn, "neb", "S1_left.xyz"), os.path.join(hcn, "neb", "S1_right.xyz"))
    os.makedirs(os.path.join(hcn, "neb"), exist_ok=True)
    write(os.path.join(hcn, "neb", "S1_left.xyz"), xyz(HCN[:2], "only CN"))
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)
    stage, detail, _ = progress(hcn, "S1")
    assert stage == "CHECK" and "the same atoms in the same order" in detail


def test_an_neb_that_did_not_converge_runs_on_from_its_last_path(hcn, capsys):
    settings(hcn)
    hcn_ends(hcn)
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)
    run(hcn, "approve", "S1", "--start", "--no-squeue")
    run(hcn, "approve", "S1", "--guess", "--no-squeue")                 # in advance (taken back by the reset)
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn, neb_converged=False)
    stage, detail, _ = progress(hcn, "S1")
    assert stage == "NEB" and "did not converge" in detail and "--stage NEB" in detail
    run(hcn, "reset", "S1", "--stage", "NEB", "--no-squeue", "--force")
    out = capsys.readouterr().out
    assert "runs on from its last path" in out
    nd = os.path.join(hcn, "calcs/Steps/S1/Step2Bb_NEB")
    assert 'Restart_ALLXYZFile "restart_path.allxyz"' in open(os.path.join(nd, "orca.inp")).read()
    assert os.path.isfile(os.path.join(nd, "restart_path.allxyz"))
    assert not os.path.exists(os.path.join(hcn, "calcs/Steps/S1/approved_guess.txt"))


def test_scan_route_with_a_chemist_in_the_loop(hcn, capsys):
    settings(hcn, neb=False)
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)
    stage, detail, action = progress(hcn, "S1")
    assert stage == "approve" and "start structure R1 optimised" in detail and "--start" in detail
    run(hcn, "approve", "S1", "--start", "--no-squeue")
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)                                   # the SCAN
    stage, detail, action = progress(hcn, "S1")
    assert stage == "approve" and "maximum at image" in detail and "--guess" in detail
    run(hcn, "approve", "S1", "--guess", "--no-squeue")
    assert progress(hcn, "S1")[2] == "prepare_optts"


def test_scan_folders_are_left_alone_on_the_neb_route(hcn, fake_sbatch, capsys):
    """SCANs written (and cancelled) before neb.enabled was switched on are neither reset nor submitted."""
    settings(hcn, neb=False, approval=False)
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)
    run(hcn, "next", "--no-squeue")                                    # the SCAN of S1 written ...
    scan = os.path.join(hcn, "calcs/Steps/S1/Step2Ba_SCAN")
    write(os.path.join(scan, "slurm-9.err"), "slurmstepd: error: *** JOB 9 ON n CANCELLED AT 2026-01-01 ***\n")
    write(os.path.join(scan, ".submitted"), "9\n")
    write(os.path.join(scan, "output.out"), "cancelled\n")
    settings(hcn, approval=False)                                      # ... then the NEB route switched on
    hcn_ends(hcn)
    capsys.readouterr()
    run(hcn, "reset", "--dry-run", "--no-squeue", "--force")
    assert "SCAN" not in capsys.readouterr().out
    run(hcn, "next", "--no-squeue")
    run(hcn, "submit", "--no-squeue")
    out = capsys.readouterr().out
    assert "Step2Bb_NEB" in out and "Step2Ba_SCAN" not in out


def test_an_end_of_one_molecule_marked_optimise_first_is_optimised(hcn, capsys):
    """'optimise first' in an end file's comment line: an end of one molecule (a conformer set up for the reaction) is
    optimised before the NEB too."""
    settings(hcn, approval=False)
    hcn_ends(hcn)
    mol = chem.read_xyz(os.path.join(hcn, "neb", "S1_left.xyz"))
    chem.write_xyz(os.path.join(hcn, "neb", "S1_left.xyz"), mol, "S1 left end, a conformer set up for it: optimise first")
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)
    stage, detail, action = progress(hcn, "S1")
    assert (stage, action) == ("NEB ends", "prepare_neb_ends") and detail == "optimised first: left (marked 'optimise first')"
    run(hcn, "next", "--no-squeue")
    ends = os.path.join(hcn, "calcs/Steps/S1/Step2Bb_Ends")
    assert os.path.isfile(os.path.join(ends, "Left", "orca.inp")) and not os.path.exists(os.path.join(ends, "Right"))
    fake_orca.finish_ready_jobs(hcn)
    assert progress(hcn, "S1")[1] == "ends ready (left optimised, right as given)"


def test_a_step_can_have_its_own_number_of_images(hcn, fake_sbatch, capsys):
    settings(hcn, approval=False, images=4)
    y = os.path.join(hcn, "project.yaml")
    text = open(y).read()
    assert "    scan:" in text
    write(y, text.replace("    scan:", "    neb_images: 100\n    scan:", 1))
    p = Project.load(hcn)
    assert not p.errors and p.steps["S1"].overrides == {"neb_images": 100}
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)                                   # Step 1 of R1 and P1
    hcn_ends(hcn)
    run(hcn, "next", "--no-squeue")
    folder = os.path.join(hcn, "calcs/Steps/S1/Step2Bb_NEB")
    inp = open(os.path.join(folder, "orca.inp")).read()
    assert "    NImages 100   # images between the two ends" in inp
    assert "neb_images" not in open(os.path.join(folder, "submit.sl")).read()
    capsys.readouterr()
    run(hcn, "validate")
    assert "4 images (own: S1 100)" in capsys.readouterr().out
    write(y, open(y).read().replace("neb_images: 100", "neb_images: 0"))
    assert any("neb_images must be a whole number" in e for e in Project.load(hcn).errors)


def test_an_neb_can_start_through_a_ts_guess(hcn, fake_sbatch, capsys):
    settings(hcn, approval=True, images=4)
    y = os.path.join(hcn, "project.yaml")
    write(y, open(y).read().replace("  images: 4\n", '  images: 4\n  ts: "neb/{step}_ts.xyz"\n', 1))
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)                                   # Step 1 of R1 and P1
    hcn_ends(hcn)
    run(hcn, "approve", "S1", "--start", "--no-squeue")
    digest = open(os.path.join(hcn, "calcs/Steps/S1/approved_start.txt")).read()
    mol = chem.read_xyz(os.path.join(hcn, "neb", "S1_left.xyz"))
    chem.write_xyz(os.path.join(hcn, "neb", "S1_ts.xyz"), mol, "S1 TS guess")
    stage, detail, _ = progress(hcn, "S1")
    assert stage == "approve" and "TS guess neb/S1_ts.xyz" in detail      # a new file: the approval no longer holds
    assert digest
    run(hcn, "approve", "S1", "--start", "--no-squeue")
    run(hcn, "next", "--no-squeue")
    folder = os.path.join(hcn, "calcs/Steps/S1/Step2Bb_NEB")
    inp = open(os.path.join(folder, "orca.inp")).read()
    assert 'NEB_TS_XYZFILE "ts_guess.xyz"' in inp and os.path.isfile(os.path.join(folder, "ts_guess.xyz"))
    assert "ts_guess.xyz" in open(os.path.join(folder, "NEB_ends.txt")).read()
    capsys.readouterr()
    run(hcn, "validate")
    assert "through a TS guess (neb.ts) for 1 step(s): S1" in capsys.readouterr().out
    bad = chem.Molecule(list(reversed(mol.symbols)), list(reversed(mol.coords)))
    chem.write_xyz(os.path.join(hcn, "neb", "S1_ts.xyz"), bad, "S1 TS guess, atoms in another order")
    os.rename(folder, folder + "_away")
    stage, detail, _ = progress(hcn, "S1")
    assert stage == "CHECK" and "does not have the atoms of the NEB ends" in detail


def test_an_neb_through_a_ts_guess_keeps_it_when_it_is_reset(hcn, fake_sbatch, capsys):
    """An NEB through a TS guess that stopped before it wrote a path (e.g. cancelled while queued) runs again from its
    two ends: 'mechflow reset' keeps ts_guess.xyz next to the input, which still names it (it was moved away with the
    old attempt, and ORCA stopped at once: CANNOT OPEN FILE ts_guess.xyz)."""
    settings(hcn, approval=True, images=4)
    y = os.path.join(hcn, "project.yaml")
    write(y, open(y).read().replace("  images: 4\n", '  images: 4\n  ts: "neb/{step}_ts.xyz"\n', 1))
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)
    hcn_ends(hcn)
    chem.write_xyz(os.path.join(hcn, "neb", "S1_ts.xyz"), chem.read_xyz(os.path.join(hcn, "neb", "S1_left.xyz")), "S1 TS guess")
    run(hcn, "approve", "S1", "--start", "--no-squeue")
    run(hcn, "next", "--no-squeue")
    run(hcn, "submit", "--no-squeue")
    folder = os.path.join(hcn, "calcs/Steps/S1/Step2Bb_NEB")
    assert os.path.isfile(os.path.join(folder, ".submitted"))
    capsys.readouterr()
    run(hcn, "reset", "S1", "--stage", "NEB", "--no-squeue", "--force")
    assert "runs again from its two ends" in capsys.readouterr().out
    assert 'NEB_TS_XYZFILE "ts_guess.xyz"' in open(os.path.join(folder, "orca.inp")).read()
    assert os.path.isfile(os.path.join(folder, "ts_guess.xyz"))


def hcn_path(root, n_frames):
    """neb/S1_path.allxyz: n_frames images from the left end to the right end (straight line), ends included"""
    from mechflow import neb as nb
    a = chem.read_xyz(os.path.join(root, "neb", "S1_left.xyz"))
    b = chem.read_xyz(os.path.join(root, "neb", "S1_right.xyz"))
    frames = []
    for k in range(n_frames):
        f = k / (n_frames - 1)
        frames.append(chem.Molecule(a.symbols, [tuple(p[c] + (q[c] - p[c]) * f for c in range(3)) for p, q in zip(a.coords, b.coords)],
                                    "S1 path image %d" % k))
    nb.write_allxyz(os.path.join(root, "neb", "S1_path.allxyz"), frames)
    return frames


def test_an_neb_can_start_from_a_path_of_its_own(hcn, fake_sbatch, capsys):
    """neb.path: a starting path (every image, e.g. points of a SCAN interpolated to 50 images) -> Restart_ALLXYZFile,
    NImages = its images between the ends (whatever neb.images says), no TS guess; the start approval covers the path;
    a reset of an NEB that never wrote a path of its own starts from it again, with the same number of images."""
    from mechflow import neb as nb
    settings(hcn, approval=True, images=4)
    y = os.path.join(hcn, "project.yaml")
    write(y, open(y).read().replace("  images: 4\n", '  images: 4\n  ts: "neb/{step}_ts.xyz"\n  path: "neb/{step}_path.allxyz"\n', 1))
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)
    hcn_ends(hcn)
    chem.write_xyz(os.path.join(hcn, "neb", "S1_ts.xyz"), chem.read_xyz(os.path.join(hcn, "neb", "S1_left.xyz")), "S1 TS guess")
    run(hcn, "approve", "S1", "--start", "--no-squeue")
    hcn_path(hcn, 9)                                                   # 7 images between the ends
    stage, detail, _ = progress(hcn, "S1")
    assert stage == "approve" and "starting path neb/S1_path.allxyz (7 images)" in detail      # a new file: approve again
    run(hcn, "approve", "S1", "--start", "--no-squeue")
    capsys.readouterr()
    run(hcn, "validate")
    out = capsys.readouterr().out
    assert "starting path (neb.path) for 1 step(s): S1 (7 images)" in out and "through a TS guess" not in out
    run(hcn, "next", "--no-squeue")
    folder = os.path.join(hcn, "calcs/Steps/S1/Step2Bb_NEB")
    inp = open(os.path.join(folder, "orca.inp")).read()
    assert 'Restart_ALLXYZFile "start_path.allxyz"' in inp and "NImages 7" in inp and "NEB_TS_XYZFILE" not in inp
    frames = nb.read_allxyz(os.path.join(folder, "start_path.allxyz"))
    left = chem.read_xyz(os.path.join(folder, "left_end.xyz"))
    assert len(frames) == 9 and frames[0].coords == left.coords
    run(hcn, "submit", "--no-squeue")
    capsys.readouterr()
    run(hcn, "reset", "S1", "--stage", "NEB", "--no-squeue", "--force")
    assert "runs again from its starting path" in capsys.readouterr().out
    inp = open(os.path.join(folder, "orca.inp")).read()
    assert 'Restart_ALLXYZFile "start_path.allxyz"' in inp and "NImages 7" in inp
    assert os.path.isfile(os.path.join(folder, "start_path.allxyz"))
    # an image with other atoms: CHECK
    bad = chem.Molecule(list(reversed(left.symbols)), list(reversed(left.coords)))
    nb.write_allxyz(os.path.join(hcn, "neb", "S1_path.allxyz"), [left, bad, left])
    os.rename(folder, folder + "_away")
    stage, detail, _ = progress(hcn, "S1")
    assert stage == "CHECK" and "does not have the atoms of the NEB ends" in detail


def test_a_step_can_choose_scan_or_neb_itself(hcn, fake_sbatch, capsys):
    """'step2: scan' under a step runs its Step 2 as a SCAN although neb.enabled is on (and 'step2: neb' the other way
    round); the start approval of a SCAN step needs no end files."""
    settings(hcn, approval=True)
    y = os.path.join(hcn, "project.yaml")
    text = open(y).read()
    write(y, text.replace("    scan:", "    step2: scan\n    scan:", 1))
    p = Project.load(hcn)
    assert not p.errors and p.steps["S1"].overrides == {"step2": "scan"}
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)                                   # Step 1 of R1 and P1
    stage, detail, action = progress(hcn, "S1")
    assert stage == "approve" and "start structure R1 optimised" in detail      # the SCAN route, no NEB ends asked for
    run(hcn, "approve", "S1", "--start", "--no-squeue")
    assert "ends:" not in open(os.path.join(hcn, "calcs/Steps/S1/approved_start.txt")).read()
    run(hcn, "next", "--no-squeue")
    assert os.path.isfile(os.path.join(hcn, "calcs/Steps/S1/Step2Ba_SCAN/orca.inp"))
    assert not os.path.exists(os.path.join(hcn, "calcs/Steps/S1/Step2Bb_NEB"))
    assert "step2" not in open(os.path.join(hcn, "calcs/Steps/S1/Step2Ba_SCAN/submit.sl")).read()
    assert "SCAN distance" in open(os.path.join(hcn, "calcs/Steps/S1/step_info.txt")).read()
    capsys.readouterr()
    run(hcn, "submit", "--no-squeue")
    assert "Step2Ba_SCAN" in capsys.readouterr().out
    write(y, open(y).read().replace("step2: scan", "step2: maybe"))
    assert any("step2 must be 'scan' or 'neb'" in e for e in Project.load(hcn).errors)


def test_a_step_can_take_the_neb_when_the_project_scans(hcn, capsys):
    settings(hcn, neb=False, approval=False)
    y = os.path.join(hcn, "project.yaml")
    write(y, open(y).read().replace("    scan:", "    step2: neb\n    scan:", 1) + "\nneb:\n  images: 4\n")
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)
    stage, detail, action = progress(hcn, "S1")
    assert stage == "waiting" and "no NEB end file neb/S1_left.xyz" in detail
    hcn_ends(hcn)
    run(hcn, "next", "--no-squeue")
    assert os.path.isfile(os.path.join(hcn, "calcs/Steps/S1/Step2Bb_NEB/orca.inp"))
    assert "Step 2 by NEB-CI (this step's step2)" in open(os.path.join(hcn, "calcs/Steps/S1/step_info.txt")).read()
    capsys.readouterr()
    run(hcn, "validate")
    assert "both end files for 1 of 1 step(s)" in capsys.readouterr().out


def test_an_neb_end_can_hold_distances_while_it_is_optimised(hcn, capsys):
    """neb/<step>_<side>.constraints: the distances an end of more than one molecule keeps while it is optimised
    (%GEOM Constraints), so that its molecules stay as set up for the step; next --refresh takes the file again; the
    approval of the start does not depend on it."""
    import pytest
    from mechflow import neb
    add_complex(hcn)
    settings(hcn, approval=True)
    hcn_ends(hcn)
    left = HCN + WATER_IN_C9
    right = [HCN[0], HCN[1], ("H", (-2.05, 0.36, 0.0))] + WATER_IN_C9
    write(os.path.join(hcn, "neb", "S2_left.xyz"), xyz(left, "S2 left"))
    write(os.path.join(hcn, "neb", "S2_right.xyz"), xyz(right, "S2 right"))
    p = Project.load(hcn)
    before = neb.ends_digest(p, p.steps["S2"])
    write(os.path.join(hcn, "neb", "S2_left.constraints"), "# held\nB 0 3   # C...O, the water stays\nB 2 3 1.9\n")
    assert neb.ends_digest(p, p.steps["S2"]) == before                 # not part of the approved start
    run(hcn, "approve", "S2", "--start", "--no-squeue")
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)                                   # Step 1
    run(hcn, "next", "--no-squeue")
    ends = os.path.join(hcn, "calcs/Steps/S2/Step2Bb_Ends")
    inp = open(os.path.join(ends, "Left", "orca.inp")).read()
    assert "%GEOM\n    Constraints" in inp and "{ B 0 3 C }   # C...O, the water stays" in inp and \
        "{ B 2 3 1.9000 C }" in inp and inp.index("%GEOM") < inp.index("* xyzfile")
    assert "Constraints" not in open(os.path.join(ends, "Right", "orca.inp")).read()     # no file: nothing held
    # the file changes before the job is submitted: next --refresh writes the input again with it
    write(os.path.join(hcn, "neb", "S2_left.constraints"), "B 1 4\n")
    run(hcn, "next", "--refresh", "--no-squeue")
    inp = open(os.path.join(ends, "Left", "orca.inp")).read()
    assert "{ B 1 4 C }" in inp and "B 0 3" not in inp
    write(os.path.join(hcn, "neb", "S2_left.constraints"), "B 1 99\n")         # a bad line: that job is left as it was
    capsys.readouterr()
    run(hcn, "next", "--refresh", "--no-squeue")
    assert "Step2Bb_Ends/Left: not rewritten (S2_left.constraints line 1: atoms from 0 to 5" in capsys.readouterr().out
    assert "{ B 1 4 C }" in open(os.path.join(ends, "Left", "orca.inp")).read()
    for bad in ("B 0 99\n", "X 1 2\n", "B 1 1\n", "B one 2\n"):
        write(os.path.join(hcn, "neb", "S2_left.constraints"), bad)
        with pytest.raises(ValueError):
            neb.read_constraints(neb.constraints_file(p, p.steps["S2"], "left"), len(left))


def test_a_reset_end_job_takes_the_held_distances_of_its_file(hcn, capsys):
    """An end optimisation written before its constraints file existed (or with other distances), then stopped:
    'mechflow reset' restarts it from its last geometry with the distances the file holds now, and --from-scratch
    has 'mechflow next' write it again with them."""
    import json
    from mechflow.orca import META
    add_complex(hcn)
    settings(hcn, approval=False)
    hcn_ends(hcn)
    left = HCN + WATER_IN_C9
    right = [HCN[0], HCN[1], ("H", (-2.05, 0.36, 0.0))] + WATER_IN_C9
    write(os.path.join(hcn, "neb", "S2_left.xyz"), xyz(left, "S2 left"))
    write(os.path.join(hcn, "neb", "S2_right.xyz"), xyz(right, "S2 right"))
    run(hcn, "next", "--no-squeue")
    fake_orca.finish_ready_jobs(hcn)                                   # Step 1
    run(hcn, "next", "--no-squeue")                                    # the end jobs, nothing held
    d = os.path.join(hcn, "calcs/Steps/S2/Step2Bb_Ends/Left")
    assert "Constraints" not in open(os.path.join(d, "orca.inp")).read()
    # it ran for a while and was cancelled (the time limit), then the constraints file came
    mol = chem.read_xyz(os.path.join(d, "left_end.xyz"))
    chem.write_xyz(os.path.join(d, "orca.xyz"), mol, "Coordinates from ORCA-job orca")
    write(os.path.join(d, "output.out"), "Program Version 6.1.0\nGEOMETRY OPTIMIZATION CYCLE   3\n")
    write(os.path.join(d, "slurm-555.err"), "slurmstepd: error: *** JOB 555 ON node CANCELLED AT 2026-01-01 ***\n")
    write(os.path.join(d, ".submitted"), "555\n")
    assert job_state(d) == "failed"
    write(os.path.join(hcn, "neb", "S2_left.constraints"), "B 0 3   # the water stays\n")
    run(hcn, "reset", "S2", "--stage", "Ends", "--no-squeue")
    assert job_state(d) == "ready"
    inp = open(os.path.join(d, "orca.inp")).read()
    assert "{ B 0 3 C }   # the water stays" in inp and "last_geometry_restart.xyz" in inp
    assert json.load(open(os.path.join(d, META)))["constraints"] == [["B 0 3 C", "the water stays"]]
    # from scratch: 'next' writes it again from the end file, with what the file holds now
    write(os.path.join(hcn, "neb", "S2_left.constraints"), "B 2 3 1.8\n")
    write(os.path.join(d, ".submitted"), "556\n")
    write(os.path.join(d, "slurm-556.err"), "slurmstepd: error: *** JOB 556 ON node CANCELLED AT 2026-01-01 ***\n")
    write(os.path.join(d, "output.out"), "Program Version 6.1.0\n")
    assert job_state(d) == "failed"
    run(hcn, "reset", "S2", "--stage", "Ends", "--from-scratch", "--no-squeue")
    run(hcn, "next", "--no-squeue")
    inp = open(os.path.join(d, "orca.inp")).read()
    assert "{ B 2 3 1.8000 C }" in inp and "B 0 3" not in inp and "* xyzfile 0 1 left_end.xyz" in inp


def test_validate_counts_the_held_distances_and_finds_a_bad_line(hcn, capsys):
    add_complex(hcn)
    settings(hcn, approval=False)
    hcn_ends(hcn)
    left = HCN + WATER_IN_C9
    right = [HCN[0], HCN[1], ("H", (-2.05, 0.36, 0.0))] + WATER_IN_C9
    write(os.path.join(hcn, "neb", "S2_left.xyz"), xyz(left, "S2 left"))
    write(os.path.join(hcn, "neb", "S2_right.xyz"), xyz(right, "S2 right"))
    write(os.path.join(hcn, "neb", "S2_left.constraints"), "B 0 3\n")
    capsys.readouterr()
    run(hcn, "validate")
    out = capsys.readouterr().out
    assert "1 NEB end(s) keep some distances while they are optimised" in out and "No problems found" in out
    write(os.path.join(hcn, "neb", "S2_right.constraints"), "B 0 42\n")
    try:
        run(hcn, "validate")
    except SystemExit:
        pass
    r = capsys.readouterr()
    assert "step S2: S2_right.constraints line 1: atoms from 0 to 5, each once: B 0 42" in r.out + r.err and \
        "1 problem(s) to fix" in r.out
