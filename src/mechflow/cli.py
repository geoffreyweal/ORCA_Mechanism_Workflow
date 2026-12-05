"""mechflow command line.

    mechflow init                  write project.yaml for the xyz files in species/
    mechflow validate              check the project, write overview.md
    mechflow next                  write every input that can be written now (Step 1 ... Step 4B, single points)
    mechflow submit                submit every prepared job (sbatch; --dry-run lists them first)
    mechflow reset                 set failed jobs up to run again (old files kept in failed_attempts/)
    mechflow sp                    run the single points (SP), when you say so (single_point.auto: false)
    mechflow chain                 next + submit under a lock (run by finished jobs when chain.enabled)
    mechflow status                where every species and step is up to
    mechflow collect               Step 5: energies, profiles, product ratios -> results/
    mechflow map                   network maps (Graphviz / Mermaid) -> maps/

Run it inside a project folder (or give -p FOLDER). See https://geoffreyweal.github.io/ORCA_Mechanism_Workflow/
"""
import argparse
import os
import shutil
import subprocess
import sys
import time
from collections import Counter

from . import __version__, chem, neb, network
from . import reset as resets
from .defaults import PROTON_TRANSFER_MODES, SETTINGS_YAML
from .energies import Energies, collect
from .orca import SUBMITTED, Queue, job_ids, job_state, parse_output, slurm_problem
from .project import PROJECT_FILE, Project, ProjectError, expression, find_project, match_any, species_sort_key
from .report import overview, plural
from .workflow import (ACCEPTED, VALIDATE, assembled, complex_parts, imaginary_settings, job_folders, prepare, pushes,
                       refresh, restart_scan, retire, scan_maximum,
                       scan_points, scan_profile_text, sp_auto, sp_enabled, sp_needed, sp_plan, sp_setup, species_result,
                       species_setup, species_sp_dir, step_progress, step_sp_dir)


def _die(msg, code=1):
    print("ERROR: " + msg, file=sys.stderr)
    sys.exit(code)


def _root(args):
    if args.project:
        if not os.path.isfile(os.path.join(args.project, PROJECT_FILE)):
            _die("no %s in %s" % (PROJECT_FILE, args.project))
        return os.path.abspath(args.project)
    root = find_project(os.getcwd())
    if not root:
        _die("no %s here or in any parent folder (run 'mechflow init' in your project folder, or use -p)" % PROJECT_FILE)
    return root


def _load(args, strict=True):
    try:
        p = Project.load(_root(args))
    except ProjectError as exc:
        _die(str(exc))
    if p.errors:
        if strict:
            for e in p.errors:
                print("ERROR: " + e, file=sys.stderr)
            _die("%d problem(s) in the project: fix them first (mechflow validate lists them)" % len(p.errors))
        print("WARNING: the project has %d problem(s); run 'mechflow validate'\n" % len(p.errors), file=sys.stderr)
    return p


def skipped_steps(p):
    """the steps of calculate.skip_steps (those that next, submit, sp and reset leave alone unless named)"""
    want = (p.settings.get("calculate") or {}).get("skip_steps") or []
    return {sid for sid in p.steps if any(match_any(sid, w) for w in want)}


def _select(p, args, calc=False):
    """the species and steps a command works on; calc=True (next, submit, sp, reset): without --step, not the steps of
    calculate.skip_steps"""
    species, steps, mechs = p.select(mech=getattr(args, "mech", None), steps=getattr(args, "step", None),
                                     species=getattr(args, "species", None), product=getattr(args, "product", None))
    if calc and not getattr(args, "step", None):
        skip = skipped_steps(p)
        steps = [st for st in steps if st.id not in skip]
    return species, steps, mechs


def _rel(p, path):
    return os.path.relpath(path, p.root)


# ============================================================================== init / validate

def cmd_init(args):
    root = os.path.abspath(args.project or os.getcwd())
    target = os.path.join(root, PROJECT_FILE)
    if os.path.exists(target) and not args.force:
        _die("%s already exists (use --force to overwrite it)" % target)
    sdir = os.path.join(root, "species")
    os.makedirs(sdir, exist_ok=True)
    files = sorted((f[:-4] for f in os.listdir(sdir) if f.lower().endswith(".xyz")), key=species_sort_key)
    L = ["# mechflow project file (https://geoffreyweal.github.io/ORCA_Mechanism_Workflow/)", "#",
         "# Species are the xyz files in species/: the file name is the species ID. Recommended names:",
         "#   R1, R2 ... reactants   I1, I2 ... intermediates   P1, P2 ... products",
         "#   C1, C2 ... catalysts and other species used during the reaction",
         "#   S1, S2 ... steps (step Sn goes through transition state TSn)",
         "# Charge and multiplicity: on the xyz comment line as 'charge=1 mult=1', or here (default 0 and 1).", "",
         "project:",
         "  name: %s              # used in Slurm job names" % os.path.basename(root).replace(" ", "_"),
         '  title: ""',
         "  atom_numbering: 0      # 0: atoms counted from 0, as in ORCA inputs; 1: from 1 (Avogadro, GaussView)",
         "", SETTINGS_YAML.rstrip("\n"), "",
         "# -------------------------------------------------------------------------------------",
         "# Species (names are only labels)",
         "# -------------------------------------------------------------------------------------",
         "species:" + ("" if files else " {}")]
    bad = []
    for sid in files:
        try:
            mol = chem.read_xyz(os.path.join(sdir, sid + ".xyz"))
            q, m = chem.comment_charge_mult(mol.comment)
            info = "%s, charge %s, mult %s" % (chem.formula_string(mol.formula), q if q is not None else "0 (default)",
                                               m if m is not None else "1 (default)")
        except (chem.XYZError, OSError) as exc:
            info = "cannot read: %s" % exc
            bad.append(sid)
        L.append('  %s: ""%s# %s' % (sid, " " * max(1, 10 - len(sid)), info))
    L += ["", "# -------------------------------------------------------------------------------------",
          "# Steps: one TS search each (SCAN -> OptTS -> IRC -> Forwards/Backwards).",
          "#   reaction: the species on each side",
          "#   scan:     from  = a species holding every atom of the step (its optimised structure starts the SCAN)",
          "#             atoms = the two atoms whose distance is scanned (numbered as in atom_numbering)",
          "#             to    = final distance in Angstrom",
          "# Example:",
          "#   S1:",
          "#     name: N adds to the carbonyl carbon",
          "#     reaction: R1 + R2 -> I1",
          "#     scan: {from: I1, atoms: [0, 7], to: 3.2}",
          "# -------------------------------------------------------------------------------------",
          "steps: {}", "",
          "# -------------------------------------------------------------------------------------",
          "# Mechanisms: species and steps from the reactants to a product. Example:",
          "#   M1:",
          "#     name: addition then elimination",
          "#     path: [R1 + R2, S1, I1, I2, S2, P1]",
          "# -------------------------------------------------------------------------------------",
          "mechanisms: {}", "",
          "energies:",
          "  reference: %s      # G = 0 for every energy profile" % (
              " + ".join(f for f in files if f.startswith("R")) or "R1 + R2"),
          "  balance_with: []    # species added to balance states, e.g. [P2, C1, C2] (water, acid, base)",
          "  temperature: 298.15",
          "  units: kJ/mol",
          "  proton_transfers: auto   # or path / steps: which proton transfers need no TS (see the docs)", ""]
    with open(target, "w") as fh:
        fh.write("\n".join(L))
    print("Wrote %s with %d species%s." % (target, len(files), "" if files else " (put your xyz files in species/)"))
    if bad:
        print("Could not read: %s" % ", ".join(bad))
    print("Next: add the steps and mechanisms, then run 'mechflow validate'.")


def cmd_validate(args):
    p = _load(args, strict=False)
    for e in p.errors:
        print("ERROR:   " + e)
    for w in p.warnings:
        print("WARNING: " + w)
    if args.verbose:
        for n in p.notes:
            print("note:    " + n)
    built = [sp for sp in p.species.values() if assembled(p, sp)]
    for sp in built:
        try:
            complex_parts(p, sp)
        except ValueError as exc:
            p.errors.append("complex %s: %s" % (sp.id, exc))
            print("ERROR:   complex %s: %s" % (sp.id, exc))
    if built:
        print("note:    %d complex(es) are built from their optimised molecules (complexes.optimise: false): %s" % (
            len(built), ", ".join("%s = %s" % (sp.id, " + ".join(pid for pid, _ in complex_parts(p, sp)))
                                  for sp in built if _parts_ok(p, sp))))
    nebs = [s for s, st in p.steps.items() if neb.enabled(p, st)]
    scans = [s for s in p.steps if s not in nebs]
    if nebs and scans:
        print("note:    Step 2 by SCAN for %d step(s) and by NEB-CI for %d (each step's own step2, else neb.enabled); SCAN: %s" % (
            len(scans), len(nebs), ", ".join(scans)))
    if nebs:
        have = [s for s in nebs if all(os.path.isfile(neb.end_file(p, p.steps[s], side)) for side, _ in neb.SIDES)]
        own = ["%s %d" % (s, neb.images(p, p.steps[s])) for s in nebs if "neb_images" in p.steps[s].overrides]
        tsg = [s for s in nebs if neb.ts_file(p, p.steps[s])]
        print("note:    Step 2 by NEB-CI (%d images%s): both end files for %d of %d step(s)%s" % (
            neb.images(p), (" (own: %s)" % ", ".join(own)) if own else "", len(have), len(nebs),
            "" if len(have) == len(nebs) else "; none yet for " + ", ".join(s for s in nebs if s not in have)))
        pths = [s for s in nebs if neb.path_file(p, p.steps[s])]
        tsg = [s for s in tsg if s not in pths]
        if tsg:
            print("note:    the NEB starts through a TS guess (neb.ts) for %d step(s): %s" % (len(tsg), ", ".join(tsg)))
        if pths:
            print("note:    the NEB starts from a starting path (neb.path) for %d step(s): %s" % (
                len(pths), ", ".join("%s (%d images)" % (s, neb.images(p, p.steps[s])) for s in pths)))
        held = 0                              # the distances NEB ends keep while they are optimised (.constraints)
        for s in have:
            for side, _ in neb.SIDES:
                cf = neb.constraints_file(p, p.steps[s], side)
                if not os.path.isfile(cf):
                    continue
                try:
                    natoms = len(chem.read_xyz(neb.end_file(p, p.steps[s], side)).symbols)
                    held += bool(neb.read_constraints(cf, natoms))
                except (ValueError, chem.XYZError) as exc:
                    p.errors.append("step %s: %s" % (s, exc))
                    print("ERROR:   " + p.errors[-1])
        if held:
            print("note:    %d NEB end(s) keep some distances while they are optimised (their .constraints files)" % held)
    if neb.approval_on(p):
        print("note:    a chemist in the loop (approval.enabled): Step 2 and the OptTS of a step wait for 'mechflow approve'")
        for what in neb.APPROVALS:
            bad = [str(x) for x in ((p.settings.get("approval") or {}).get(what) or []) if str(x) not in p.steps]
            if bad:
                print("WARNING: approval.%s: unknown step(s) %s" % (what, ", ".join(bad)))
    unused_sp = [s for s, sp in p.species.items() if not sp.used_by]
    unused_st = [s for s, st in p.steps.items() if not st.used_by]
    if unused_sp:
        print("note:    species not used by any step or mechanism: %s" % ", ".join(unused_sp))
    if unused_st:
        print("note:    steps not used by any mechanism: %s" % ", ".join(unused_st))
    text = overview(p)
    with open(p.path("overview.md"), "w") as fh:
        fh.write(text)
    n_states = sum(len(m.states) for m in p.mechanisms.values())
    own = [m.id for m in p.mechanisms.values() if m.reference]
    print("\n%s, %s, %s (%s, balanced against %s%s)." % (
        plural(len(p.species), "species", "species"), plural(len(p.steps), "step"),
        plural(len(p.mechanisms), "mechanism"), plural(n_states, "state"), expression(p.reference),
        "; %s use their own reference" % ", ".join(own) if own else ""))
    print("Wrote overview.md")
    if p.errors:
        print("\n%d problem(s) to fix." % len(p.errors))
        sys.exit(1)
    print("No problems found." if not p.warnings else "No errors (%d warning(s))." % len(p.warnings))


def _parts_ok(p, sp):
    try:
        complex_parts(p, sp)
        return True
    except ValueError:
        return False


# ============================================================================== progress

def cmd_status(args):
    p = _load(args, strict=False)
    species, steps, _ = _select(p, args)
    q = Queue(enabled=not args.no_squeue)
    counts = Counter()
    if not args.steps_only and species:
        print("SPECIES (Step 1 optimisation)")
        for sp in species:
            if assembled(p, sp):
                label, note = _built_status(p, sp, q)
                counts["species " + label] += 1
                if not (args.brief and label == "built"):
                    print("  %-7s %-10s %s" % (sp.id, label, note))
                continue
            r = species_result(p, sp, q)
            label = "ok" if r["ok"] else ("CHECK" if r["state"] == "finished" else r["state"])
            counts["species " + label] += 1
            if args.brief and (r["ok"] or label == "absent"):
                continue
            print("  %-7s %-10s %s" % (sp.id, label, r["note"] or sp.name))
    skip = skipped_steps(p)
    if steps:
        print("\nSTEPS (%s -> OptTS -> IRC -> Forwards/Backwards)" % (("NEB ends -> NEB" if all(neb.enabled(p, st) for st in steps) else
                                                                     "SCAN" if not any(neb.enabled(p, st) for st in steps) else
                                                                     "SCAN or NEB ends -> NEB")))
        for st in steps:
            if st.id in skip:
                counts["steps skipped"] += 1
                if not args.brief:
                    print("  %-7s %-8s %s" % (st.id, "skipped", "calculate.skip_steps in project.yaml"))
                continue
            stage, detail, action = step_progress(p, st, q)
            counts["steps " + stage] += 1
            if args.brief and stage in ("DONE", "waiting"):
                continue
            print("  %-7s %-8s %s%s" % (st.id, stage, detail, "   -> mechflow next" if action else ""))
    if sp_enabled(p):
        need = [sp for sp in species if sp_needed(p, sp)]
        spc = Counter(job_state(species_sp_dir(p, sp.id), q) for sp in need)
        spc.update(job_state(step_sp_dir(p, st.id), q) for st in steps)
        method = str((p.settings.get("single_point") or {}).get("method", "")).lstrip("!").strip()
        skipped = len(species) - len(need)
        print("\nSINGLE POINTS (%s): %s%s" % (method, ", ".join("%s %d" % kv for kv in sorted(spc.items())),
                                             ("; %d complex(es) of several molecules need none" % skipped) if skipped else ""))
        if spc.get("failed"):
            print("  failed: " + " ".join(
                [sp.id for sp in need if job_state(species_sp_dir(p, sp.id), q) == "failed"] +
                [st.ts for st in steps if job_state(step_sp_dir(p, st.id), q) == "failed"]))
        if not sp_auto(p):
            write, ready, waiting = sp_plan(p, species, steps, q)
            if write or ready:
                print("  %d can be run now: 'mechflow sp' (it writes and submits them; --dry-run lists them)" % (len(write) + len(ready)))
    sp_c = ", ".join("%s %d" % (k.split(" ", 1)[1], v) for k, v in sorted(counts.items()) if k.startswith("species"))
    st_c = ", ".join("%s %d" % (k.split(" ", 1)[1], v) for k, v in sorted(counts.items()) if k.startswith("steps"))
    print("\nSpecies: %s\nSteps:   %s" % (sp_c or "-", st_c or "-"))
    if counts.get("species absent"):
        print("(%d species have no Step 1 input yet: run 'mechflow next')" % counts["species absent"])
    if counts.get("steps approve"):
        print("%d step(s) wait for you: look at them, then 'mechflow approve <steps> --start' (where Step 2 starts) "
              "or '--guess' (the TS guess); then 'mechflow next' and 'mechflow submit'" % counts["steps approve"])
    built = [sp for sp in species if assembled(p, sp)]
    if built:
        print("(%d complex(es) are built from their optimised molecules when their SCANs start: complexes.optimise is false)"
              % len(built))
    stale = [sp for sp in built if job_state(p.species_job_dir(sp.id), q) in ("submitted", "running")]
    if stale:
        ids = sorted(set(i for sp in stale for i in job_ids(p.species_job_dir(sp.id))))
        print("%d of them still have a Step 1 job in Slurm, written before, that is not needed%s" % (
            len(stale), (": scancel " + " ".join(ids)) if ids else ""))
    failed = resets.plan(p, resets.select_jobs(p, [] if args.steps_only else species, [st for st in steps if st.id not in skip]), q)[0]
    if failed:
        print("%d failed job(s): 'mechflow reset' sets them up to run again, then 'mechflow submit' "
              "('mechflow reset --dry-run' shows what it would do)." % len(failed))


def _built_status(p, sp, q):
    """(label, note) of a complex built from its optimised molecules (complexes.optimise: false)."""
    try:
        parts = " + ".join(pid for pid, _ in complex_parts(p, sp))
    except ValueError as exc:
        return "CHECK", "cannot be built from its molecules: %s" % exc
    waiting = [pid for pid in parts.split(" + ") if not species_result(p, p.species[pid], q)["ok"]]
    if waiting:
        label, note = "waiting", "built from %s (no Step 1 of its own); waiting for Step 1 of %s" % (parts, ", ".join(waiting))
    else:
        label, note = "built", "built from the optimised %s when its SCAN starts (no Step 1 of its own)" % parts
    d = p.species_job_dir(sp.id)
    old = job_state(d, q)
    if old in ("submitted", "running"):
        ids = sorted(job_ids(d))
        note += "; its own Step 1 job (written before) is not needed: scancel %s" % " ".join(ids) if ids else \
            "; its own Step 1 job (written before) is %s but not needed" % old
    return label, note


def cmd_next(args):
    p = _load(args)
    q = Queue(enabled=not args.no_squeue)
    if args.target:
        try:
            st = p.resolve_step(args.target)
        except ProjectError as exc:
            _die(str(exc))
        if args.image is not None:
            t3 = os.path.join(p.step_dir(st.id), "Step3_Opt_TS")
            if job_state(t3, q) != "absent":
                if not args.force:
                    _die("%s already has a Step3_Opt_TS; add --force to replace it (the old one is kept as "
                         "Step3_Opt_TS_old1, ...)" % st.id)
                print("moved the old OptTS to %s" % _rel(p, retire(t3)))
            try:
                print("%s: %s" % (st.id, prepare(p, st, "prepare_optts", image=args.image)))
            except ValueError as exc:
                _die(str(exc))
            return
        stage, detail, action = step_progress(p, st, q)
        if not action:
            print("%s: %s - %s (nothing to prepare)" % (st.id, stage, detail))
            return
        print("%s: %s" % (st.id, prepare(p, st, action)))
        return
    species, steps, _ = _select(p, args, calc=True)
    if args.refresh:
        n = refresh(p, job_folders(p, species, steps), q)
        print("rewrote %d prepared job(s) from the current settings" % n)
    n_sp = n_st = 0
    for sp in species:
        msg, warn = species_setup(p, sp, q)
        if msg:
            print("%-7s %s%s" % (sp.id, "WARNING: " if warn else "", msg))
            n_sp += 0 if warn else 1
    for st in steps:
        stage, detail, action = step_progress(p, st, q)
        if action:
            try:
                print("%-7s %s" % (st.id, prepare(p, st, action)))
                n_st += 1
            except (ValueError, OSError) as exc:
                print("%-7s could not prepare %s: %s" % (st.id, stage, exc))
    n_push = _auto_push(p, species, steps, q)
    n_sp_jobs = 0
    if sp_auto(p):                 # single_point.auto: the single points (SP) of every optimised species and TS
        for item, kind, lab in [(sp, "species", sp.id) for sp in species] + [(st, "step", st.id) for st in steps]:
            msg = sp_setup(p, item, kind, q)
            if msg:
                print("%-7s %s" % (lab, msg))
                n_sp_jobs += 1
    print("\nPrepared %d species, %d step stage(s), %d single point(s)%s. Next: mechflow submit" % (
        n_sp, n_st, n_sp_jobs, " and %d restart(s) pushed along imaginary modes" % n_push if n_push else "")
          if (n_sp or n_st or n_sp_jobs or n_push) else "\nNothing new to prepare (see 'mechflow status').")


def _auto_push(p, species, steps, q):
    """imaginary.auto: restart every optimisation that finished with imaginary frequencies it should not have from its
    last geometry pushed along them, at most imaginary.max_pushes times per job. Returns how many were restarted."""
    auto, most, amplitude = imaginary_settings(p)
    if not auto:
        return 0
    actions, _ = resets.plan(p, resets.select_jobs(p, species, steps), q, imaginary=True)
    stamp = time.strftime("%Y-%m-%d_%H-%M-%S")
    n = 0
    for job, how, why in actions:
        done = pushes(job.folder)
        if done >= most:
            continue                             # status says it needs you
        try:
            _, what = resets.apply(p, job, how, stamp, amplitude)
        except (OSError, ValueError) as exc:
            print("%-7s %s %s: could not be pushed (%s)" % (job.item, job.stage, why, exc))
            continue
        print("%-7s %s %s: %s (push %d of %d)" % (job.item, job.stage, why, what, done + 1, most))
        n += 1
    return n


def _submit_once(folder):
    """sbatch one prepared job. The .submitted file is made (atomically) before sbatch runs, so a job is never
    submitted twice, even by two mechflow commands at once; it is removed again if sbatch fails.
    Returns (True, job id) or (False, why)."""
    marker = os.path.join(folder, SUBMITTED)
    try:
        fd = os.open(marker, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        return False, "already submitted (see its .submitted file)"
    os.close(fd)
    try:
        res = subprocess.run(["sbatch", "--parsable", "submit.sl"], cwd=folder, capture_output=True, text=True,
                             timeout=300)
    except FileNotFoundError:
        os.remove(marker)
        return False, "sbatch not found: run mechflow submit on the cluster (or use --local to run the jobs here)"
    except (OSError, subprocess.SubprocessError) as exc:
        os.remove(marker)
        return False, "sbatch could not be run: %s" % exc
    jid = res.stdout.strip().split(";")[0]
    if res.returncode != 0 or not jid.isdigit():
        os.remove(marker)
        return False, "sbatch: %s" % (res.stderr.strip() or res.stdout.strip() or "exit code %d" % res.returncode)
    with open(marker, "w") as fh:
        fh.write(jid + "\n")
    return True, jid


def cmd_submit(args):
    p = _load(args)
    species, steps, _ = _select(p, args, calc=True)
    q = Queue(enabled=not args.no_squeue)
    # the single points only with single_point.auto; otherwise 'mechflow sp' submits them
    ready = [f for f in job_folders(p, species, steps, with_sp=sp_auto(p)) if job_state(f, q) == "ready"]
    if args.limit:
        ready = ready[:args.limit]
    if not ready:
        print("No prepared jobs waiting to be submitted (run 'mechflow next' first?).")
        return
    if args.dry_run:
        for f in ready:
            print("would submit  %s" % _rel(p, f))
        print("\n%d job(s) would be submitted (dry run: nothing was submitted)." % len(ready))
        return
    if args.local:
        path = p.path("run_ready.sh")
        with open(path, "w") as fh:
            fh.write("#!/bin/bash\n# %d prepared job(s), run one after the other on this computer (no Slurm).\n"
                     "# Written by 'mechflow submit --local'. Run it from %s\nset -u\norca_exe=$(which orca)\n"
                     % (len(ready), p.root))
            for f in ready:
                rel = _rel(p, f)
                fh.write('( cd "%s" && echo local > %s && "$orca_exe" orca.inp > output.out ; echo "finished %s" )\n'
                         % (rel, SUBMITTED, rel))
        os.chmod(path, 0o755)
        print("Wrote %s with %d job(s). Run it with:  bash run_ready.sh" % (_rel(p, path), len(ready)))
        return
    n = failed = 0
    for f in ready:
        ok, msg = _submit_once(f)
        if ok:
            n += 1
            print("submitted %-10s %s" % (msg, _rel(p, f)))
            continue
        if msg.startswith("sbatch not found"):
            _die(msg)
        failed += 1
        print("NOT submitted %s: %s" % (_rel(p, f), msg))
    print("\nSubmitted %d job(s).%s 'mechflow status' shows how they are doing." % (
        n, (" %d could not be submitted (see above)." % failed) if failed else ""))


def cmd_reset(args):
    p = _load(args, strict=False)
    try:
        stages = resets.parse_stages(args.stage) if args.stage else None
    except ValueError as exc:
        _die(str(exc))
    filtered = bool(args.mech or args.product or args.step or args.species)
    if args.imaginary and args.from_scratch:
        _die("--imaginary restarts from the last geometry pushed along the imaginary modes, so not with --from-scratch")
    if args.amplitude is None:
        args.amplitude = imaginary_settings(p)[2]
    if args.imaginary and not args.amplitude:
        _die("--amplitude must not be 0")
    if args.redo_done and not (args.ids or filtered):
        _die("--redo-done also resets jobs that finished, so name them: species or step IDs (or --species, --step, "
             "--mech or --product)")
    if args.ids:
        species, steps = [], []
        for ident in args.ids:
            sps = [sp for sid, sp in p.species.items() if match_any(sid, ident)]
            sts = [st for sid, st in p.steps.items() if match_any(sid, ident)]
            if not sps and not sts:
                _die("'%s' is not a species or step ID" % ident)
            species += [x for x in sps if x not in species]
            steps += [x for x in sts if x not in steps]
    else:
        species, steps, _ = _select(p, args, calc=True)
    q = Queue(enabled=not args.no_squeue)
    actions, notes = resets.plan(p, resets.select_jobs(p, species, steps, stages), q, redo_done=args.redo_done,
                                 from_scratch=args.from_scratch, downstream_too=args.downstream, force=args.force,
                                 named=bool(args.ids or filtered or stages), stages=stages, imaginary=args.imaginary)
    stamp = time.strftime("%Y-%m-%d_%H-%M-%S")
    n, scratch = 0, False
    for job, how, why in actions:
        if args.dry_run:
            what = resets.describe(job, how, args.amplitude)
        else:
            try:
                dest, what = resets.apply(p, job, how, stamp, args.amplitude)
            except (OSError, ValueError) as exc:
                print("%-7s %-6s %-28s NOT reset: %s" % (job.item, job.stage, why, exc))
                continue
            if dest:
                what += "   [its files: %s]" % _rel(p, dest)
        n += 1
        scratch = scratch or how == "scratch"
        print("%-7s %-6s %-28s -> %s" % (job.item, job.stage, why, what))
    for note in notes:
        print("note: " + note)
    if not actions:
        print("Nothing to reset%s." % (
            " (no finished optimisation has imaginary frequencies it should not have)" if args.imaginary else
            "" if args.redo_done else " (only failed jobs are reset: add --redo-done, with IDs, to redo finished ones)"))
        return
    if args.dry_run:
        print("\n%d job(s) would be reset (dry run: nothing was changed)." % n)
        return
    print("\nReset %d job(s). The files of the earlier attempts are in failed_attempts/ in each job's folder." % n)
    print("Next: %s" % ("'mechflow next' (it writes the stages that start from scratch), then 'mechflow submit'."
                        if scratch else "'mechflow submit'."))


CHAIN_LOCK = ".mechflow_chain.lock"


def _take_lock(path, wait, stale=1800):
    """A lock folder (mkdir is atomic, also on cluster file systems). A lock older than `stale` seconds is
    left over from a job that was killed, and is taken over."""
    t0 = time.time()
    while True:
        try:
            os.mkdir(path)
            with open(os.path.join(path, "owner"), "w") as fh:
                fh.write("%s %s %s\n" % (os.uname()[1], os.getpid(), os.environ.get("SLURM_JOB_ID", "-")))
            return True
        except FileExistsError:
            try:
                if time.time() - os.path.getmtime(path) > stale:
                    shutil.rmtree(path, ignore_errors=True)
                    continue
            except OSError:
                continue
            if time.time() - t0 >= wait:
                return False
            time.sleep(min(5.0, max(wait / 20.0, 0.05)))


def cmd_sp(args):
    """Run the single points (SP), when you say so: write the missing ones and submit every prepared one."""
    p = _load(args)
    if not sp_enabled(p):
        _die("single_point.enabled is false in project.yaml, so this project has no single points")
    species, steps, _ = _select(p, args, calc=True)
    q = Queue(enabled=not args.no_squeue)
    write, ready, waiting = sp_plan(p, species, steps, q, all_ts=args.all_ts)
    lab = lambda kind, item: item.id if kind == "species" else item.ts            # noqa: E731
    method = str((p.settings.get("single_point") or {}).get("method", "")).lstrip("!").strip()
    if args.dry_run:
        for kind, item in write:
            print("would write and submit  %s" % lab(kind, item))
        for f in ready:
            print("would submit            %s" % _rel(p, f))
        print("\n%d single point(s) (%s) would be run (dry run: nothing was written or submitted)." % (len(write) + len(ready), method))
    else:
        for kind, item in write:
            msg = sp_setup(p, item, kind, q)
            if msg:
                print("%-7s %s" % (lab(kind, item), msg))
                ready.append(species_sp_dir(p, item.id) if kind == "species" else step_sp_dir(p, item.id))
        n = failed = 0
        if not args.write_only:
            for f in ready:
                ok, msg = _submit_once(f)
                if ok:
                    n += 1
                    print("submitted %-10s %s" % (msg, _rel(p, f)))
                    continue
                if msg.startswith("sbatch not found"):
                    _die(msg + " (or use --write-only)")
                failed += 1
                print("NOT submitted %s: %s" % (_rel(p, f), msg))
        print("\n%s %d single point(s) (%s).%s" % ("Wrote" if args.write_only else "Submitted", len(ready) if args.write_only else n,
                                                  method, (" %d could not be submitted (see above)." % failed) if failed else ""))
    if waiting:
        print("%d structure(s) are not ready for one yet: species whose Step 1 is not usable, TSs whose step is not DONE%s "
              "('mechflow status')." % (waiting, "" if args.all_ts else " (--all-ts: also TSs with one imaginary frequency)"))


def cmd_chain(args):
    """What a finished job runs: write every input that can be written now and submit it, one job at a time."""
    root = _root(args)
    # chain switched off since the job was submitted (its script still ends with 'mechflow chain'): start nothing
    if not ((_load(args, strict=False).settings.get("chain") or {}).get("enabled")):
        print("mechflow chain: chain.enabled is not true in %s, so nothing is started (run 'mechflow next' and "
              "'mechflow submit' yourself)" % PROJECT_FILE)
        return
    lock = os.path.join(root, CHAIN_LOCK)
    if not _take_lock(lock, args.wait):
        _die("another 'mechflow chain' has held %s for %.0f s: run 'mechflow next' and 'mechflow submit' later"
             % (lock, args.wait))
    try:
        extra = ["--no-squeue"] if args.no_squeue else []
        print("mechflow chain (%s): what this job lets start" % time.strftime("%Y-%m-%d %H:%M:%S"))
        cmd_next(build_parser().parse_args(["-p", root, "next"] + extra))
        cmd_submit(build_parser().parse_args(["-p", root, "submit"] + extra))
    finally:
        shutil.rmtree(lock, ignore_errors=True)


def cmd_check(args):
    d = os.path.abspath(args.folder)
    print("job state: %s" % job_state(d, Queue(enabled=not args.no_squeue)))
    out = os.path.join(d, "output.out")
    if not os.path.isfile(out):
        return
    r = parse_output(out)
    print("terminated normally:    %s" % r["terminated_normally"])
    print("optimisation converged: %s" % r["opt_converged"])
    if r["irc_converged"]:
        print("IRC directions converged: %d of 2" % r["irc_converged"])
    if r["freqs"]:
        print("imaginary frequencies:  %d %s" % (len(r["imag"]), ", ".join("%.2f" % f for f in r["imag"])))
    if r["gibbs"] is not None:
        print("Final Gibbs free energy:   %.8f Eh" % r["gibbs"])
    if r["e_el"] is not None:
        print("FINAL SINGLE POINT ENERGY: %.8f Eh" % r["e_el"])
    prob = slurm_problem(d)
    if prob:
        print("Slurm reports: %s" % prob)


def cmd_scan_profile(args):
    p = _load(args, strict=False)
    try:
        st = p.resolve_step(args.step_ref)
    except ProjectError as exc:
        _die(str(exc))
    pts = scan_points(p.step_dir(st.id), *st.atoms)
    mol = p.species[st.start].mol
    print("%s (%s): SCAN of %s-%s, %s" % (st.id, st.ts, p.atom_label(mol, st.atoms[0]), p.atom_label(mol, st.atoms[1]),
                                        st.name))
    print(scan_profile_text(pts, scan_maximum(pts)))


def cmd_restart_scan(args):
    p = _load(args)
    try:
        st = p.resolve_step(args.step_ref)
        print("%s: %s" % (st.id, restart_scan(p, st)))
    except (ProjectError, ValueError) as exc:
        _die(str(exc))


def cmd_accept(args):
    p = _load(args, strict=False)
    for ident in args.ids:
        if ident in p.species:
            d = p.species_job_dir(ident)
            what = "the Step 1 structure of %s (bond changes accepted)" % ident
        elif ident in p.steps and os.path.isdir(os.path.join(p.step_dir(ident), neb.NEB_ENDS)) and \
                not os.path.isfile(os.path.join(p.step_dir(ident), neb.NEB, "orca.inp")):
            d = os.path.join(p.step_dir(ident), neb.NEB_ENDS)
            what = "the optimised NEB ends of %s (bond changes accepted)" % ident
        elif ident in p.steps:
            d = os.path.join(p.step_dir(ident), VALIDATE)
            what = "the Step 4B end points of %s" % ident
            if not os.path.isdir(d) and os.path.isdir(os.path.join(p.step_dir(ident), "Step4A_IRC")):
                os.makedirs(d)                  # its IRC ends were not optimised (complexes.optimise: false)
        else:
            _die("'%s' is not a species or step ID" % ident)
        if not os.path.isdir(d):
            _die("%s has nothing to accept yet (%s does not exist)" % (ident, _rel(p, d)))
        with open(os.path.join(d, ACCEPTED), "w") as fh:
            fh.write("accepted with 'mechflow accept'\n")
        print("accepted %s" % what)


def cmd_approve(args):
    p = _load(args, strict=False)
    what = "guess" if args.guess else "start"
    steps = []
    for ident in args.ids:
        pair = [st for sid, st in p.steps.items() if len(sid) == len(ident) + 1 and sid.startswith(ident)
                and sid[-1].isalpha()] if ident not in p.steps else []
        if pair:                                   # S5 = S5a and S5b
            steps += pair
            continue
        try:
            steps.append(p.resolve_step(ident))
        except ProjectError as exc:
            _die(str(exc))
    if not neb.approval_on(p) and not args.undo:
        print("note: approval.enabled is false in project.yaml, so nothing waits for an approval (it is recorded anyway)")
    q = Queue(enabled=not args.no_squeue)
    for st in steps:
        if args.undo:
            print("%-7s %s" % (st.id, "approval of the %s taken back" % what if neb.unapprove(p, st, what)
                                else "had no approval of the %s to take back" % what))
            continue
        stage, detail, _ = step_progress(p, st, q)
        if what == "guess" and not (stage == "approve" and "--guess" in detail):
            print("%-7s approved the TS guess in advance (now: %s - %s)" % (st.id, stage, detail))
        elif what == "start" and not (stage == "approve" and "--start" in detail):
            print("%-7s approved the start in advance (now: %s - %s)" % (st.id, stage, detail))
        else:
            print("%-7s approved the %s" % (st.id, "TS guess" if what == "guess" else "start"))
        neb.approve(p, st, what, args.note or "")
    print("\nNext: mechflow next, then mechflow submit")


def cmd_collect(args):
    p = _load(args, strict=False)
    _, _, mechs = _select(p, args)
    if args.level == "sp" and not sp_enabled(p):
        _die("--level sp needs single_point.enabled: true in project.yaml")
    text = collect(p, mechs, queue=Queue(enabled=not args.no_squeue), proton_transfers=args.proton_transfers,
                   level=args.level)
    print(text)
    print("Written to %s" % _rel(p, p.path("results")))


def cmd_map(args):
    p = _load(args, strict=False)
    _, _, mechs = _select(p, args)
    if not mechs:
        _die("no mechanisms selected")
    q = Queue(enabled=not args.no_squeue)
    status = None
    if args.status:
        sp_status = {sid: network.species_status(species_result(p, sp, q)) for sid, sp in p.species.items()}
        st_status = {sid: network.step_status(*step_progress(p, st, q)) for sid, st in p.steps.items()}
        status = (sp_status, st_status)
    energies = Energies(p, q) if args.energies else None
    outdir = p.path(args.out)
    os.makedirs(outdir, exist_ok=True)
    groups = [(args.name, mechs, "")]
    if args.by_product:
        prods = sorted(set(m.product for m in mechs))
        groups = [("%s_%s" % (args.name, pr.replace(" ", "").replace("+", "_")), [m for m in mechs if m.product == pr],
                   " giving %s" % pr) for pr in prods]
    formats = [f.strip() for f in args.format.split(",") if f.strip()]
    for name, ms, extra in groups:
        g = network.build(p, ms)
        title = "%s: %s%s" % (p.settings["project"].get("title") or p.name, plural(len(ms), "mechanism"), extra)
        dot = os.path.join(outdir, name + ".dot")
        with open(dot, "w") as fh:
            fh.write(network.to_dot(p, g, title, status, energies, args.colour_mechanisms, not args.no_names,
                                    args.direction))
        mmd = network.to_mermaid(p, g, status, not args.no_names)
        with open(os.path.join(outdir, name + ".mmd"), "w") as fh:
            fh.write(mmd)
        with open(os.path.join(outdir, name + ".md"), "w") as fh:
            fh.write("# %s\n\n```mermaid\n%s```\n" % (title, mmd))
        done, problem = network.render(dot, [f for f in formats if f not in ("dot", "mermaid", "md")])
        print("%s: %d nodes, %d connections -> %s" % (name, len(g.nodes), len(g.edges), ", ".join(
            _rel(p, x) for x in [dot, os.path.join(outdir, name + ".md")] + done)))
        if problem:
            print("  " + problem)


def cmd_atoms(args):
    p = _load(args, strict=False)
    if args.species not in p.species or p.species[args.species].mol is None:
        _die("unknown species '%s'" % args.species)
    sp = p.species[args.species]
    mol = sp.mol
    if args.optimised:
        r = species_result(p, sp)
        if not r["xyz"]:
            _die("%s has no optimised structure yet" % sp.id)
        mol = chem.read_xyz(r["xyz"])
    b = chem.bonds(mol, p.tolerance)
    adj = chem.adjacency(len(mol), b)
    if args.pair:
        i, j = (a - p.index_base for a in args.pair)
        if not (0 <= i < len(mol) and 0 <= j < len(mol)):
            _die("atoms are numbered %d to %d" % (p.index_base, len(mol) - 1 + p.index_base))
        d = chem.distance(mol.coords, i, j)
        bonded = chem.is_bonded(mol, i, j, p.tolerance)
        print("%s-%s in %s: %.3f A, %s" % (p.atom_label(mol, i), p.atom_label(mol, j), sp.id, d,
                                          "bonded" if bonded else "not bonded"))
        if bonded:
            print("A SCAN would stretch this bond, e.g.  scan: {from: %s, atoms: [%d, %d], to: %.1f}" % (
                sp.id, args.pair[0], args.pair[1], max(float(p.settings["scan"].get("stretch_to", 3.2)), d + 1.2)))
        else:
            to = 1.05 * (chem.COVALENT_RADIUS[mol.symbols[i]] + chem.COVALENT_RADIUS[mol.symbols[j]])
            print("A SCAN would bring them together, e.g.  scan: {from: %s, atoms: [%d, %d], to: %.2f}" % (
                sp.id, args.pair[0], args.pair[1], to))
        return
    print("%s %s  %s  charge %d  mult %d  (atoms numbered from %d)" % (sp.id, sp.name, sp.formula_str, sp.charge,
                                                                     sp.mult, p.index_base))
    for k in range(len(mol)):
        nb = ", ".join("%s (%.2f)" % (p.atom_label(mol, x), chem.distance(mol.coords, k, x)) for x in sorted(adj[k]))
        print("  %4d  %-2s  bonded to: %s" % (k + p.index_base, mol.symbols[k], nb or "-"))


# ============================================================================== main

def build_parser():
    ap = argparse.ArgumentParser(prog="mechflow", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version="mechflow " + __version__)
    ap.add_argument("-p", "--project", help="project folder (default: the folder holding project.yaml, here or above)")
    sub = ap.add_subparsers(dest="cmd", metavar="command")

    def filters(q):
        q.add_argument("--mech", help="mechanisms, e.g. M1A,M6B or a family M7 (comma separated)")
        q.add_argument("--product", help="mechanisms giving this product, e.g. P1a")
        q.add_argument("--step", help="steps, e.g. S5,S7a or a range S1-S10 (S5 includes S5a and S5b)")
        q.add_argument("--species", help="species, e.g. I4a,I4b")

    def squeue_flag(q):
        q.add_argument("--no-squeue", action="store_true", help="do not ask Slurm which jobs are in the queue")

    q = sub.add_parser("init", help="write project.yaml for the xyz files in species/")
    q.add_argument("--force", action="store_true", help="overwrite an existing project.yaml")
    q.set_defaults(func=cmd_init)

    q = sub.add_parser("validate", help="check the project and write overview.md")
    q.add_argument("-v", "--verbose", action="store_true", help="also show notes")
    q.set_defaults(func=cmd_validate)

    q = sub.add_parser("status", help="where every species and step is up to")
    filters(q)
    squeue_flag(q)
    q.add_argument("--brief", action="store_true", help="hide finished items and species not started")
    q.add_argument("--steps-only", action="store_true", help="only show the steps")
    q.set_defaults(func=cmd_status)

    q = sub.add_parser("next", help="write every input that can be written now")
    filters(q)
    squeue_flag(q)
    q.add_argument("target", nargs="?", help="only this step (ID or folder)")
    q.add_argument("--image", type=int, help="with a step: use this SCAN image as the TS guess")
    q.add_argument("--force", action="store_true", help="with --image: replace an existing Step3_Opt_TS")
    q.add_argument("--refresh", action="store_true",
                   help="first rewrite prepared (not yet submitted) inputs from the current settings")
    q.set_defaults(func=cmd_next)

    q = sub.add_parser("submit", help="submit every prepared job (sbatch)")
    filters(q)
    squeue_flag(q)
    q.add_argument("--dry-run", "--dry_run", dest="dry_run", action="store_true",
                   help="list the jobs that would be submitted, without submitting anything")
    q.add_argument("--run", action="store_true", help=argparse.SUPPRESS)   # submit used to need it; now a no-op
    q.add_argument("--local", action="store_true", help="write run_ready.sh to run the jobs here without Slurm")
    q.add_argument("--limit", type=int, help="at most this many jobs")
    q.set_defaults(func=cmd_submit)

    q = sub.add_parser("reset", help="set failed jobs up to run again (old files kept in failed_attempts/)",
                       description=resets.__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("ids", nargs="*", help="species or step IDs (S5 includes S5a and S5b); default: every failed job")
    filters(q)
    squeue_flag(q)
    q.add_argument("--stage", help="only these stages, comma separated: Step1, SP, SCAN, OptTS, IRC, Fwd, Bwd "
                                   "(4B = Fwd and Bwd)")
    q.add_argument("--from-scratch", "--from_scratch", dest="from_scratch", action="store_true",
                   help="start the stages again from the beginning: 'mechflow next' writes them again from the "
                        "previous stage's result")
    q.add_argument("--downstream", action="store_true",
                   help="also reset, from scratch, the later stages that used the results of the jobs reset")
    q.add_argument("--redo-done", "--redo_done", dest="redo_done", action="store_true",
                   help="also reset jobs that finished (only with IDs or --species / --step / --mech / --product)")
    q.add_argument("--force", action="store_true",
                   help="also reset submitted jobs whose state is unknown because squeue could not be asked "
                        "(make sure they are not running)")
    q.add_argument("--imaginary", action="store_true",
                   help="redo the optimisations that finished with imaginary frequencies they should not have (a "
                        "minimum: any; a TS: more than one), from their last geometry pushed along those modes")
    q.add_argument("--amplitude", type=float,
                   help="with --imaginary: how far (Angstrom) the atom that moves most is pushed (default: "
                        "imaginary.amplitude, 0.3; negative: the other way)")
    q.add_argument("--dry-run", "--dry_run", dest="dry_run", action="store_true",
                   help="show what would be reset, without changing anything")
    q.set_defaults(func=cmd_reset)

    q = sub.add_parser("sp", help="run the single points (SP), when you say so: write the missing ones and submit them")
    filters(q)
    squeue_flag(q)
    q.add_argument("--all-ts", action="store_true",
                   help="also the TSs whose OptTS has one imaginary frequency but whose step is not DONE (validated) yet")
    q.add_argument("--dry-run", "--dry_run", dest="dry_run", action="store_true", help="list them, without writing or submitting")
    q.add_argument("--write-only", action="store_true", help="write them, without submitting")
    q.set_defaults(func=cmd_sp)

    q = sub.add_parser("chain", help="write and submit every stage that can start now, under a lock "
                                     "(what a finished job runs when chain.enabled)")
    squeue_flag(q)
    q.add_argument("--wait", type=float, default=1200, help="seconds to wait for another chain to finish (1200)")
    q.set_defaults(func=cmd_chain)

    q = sub.add_parser("check", help="the procedure's checks on one ORCA job folder")
    q.add_argument("folder")
    squeue_flag(q)
    q.set_defaults(func=cmd_check)

    q = sub.add_parser("scan-profile", help="energy profile of a step's SCAN")
    q.add_argument("step_ref")
    q.set_defaults(func=cmd_scan_profile)

    q = sub.add_parser("restart-scan", help="restart a SCAN from its last converged point")
    q.add_argument("step_ref")
    q.set_defaults(func=cmd_restart_scan)

    q = sub.add_parser("accept", help="accept a Step 1 structure or Step 4B result that was flagged CHECK")
    q.add_argument("ids", nargs="+", help="species or step IDs")
    q.set_defaults(func=cmd_accept)

    q = sub.add_parser("approve", help="approve where a step's Step 2 starts (--start) or its TS guess (--guess), "
                                       "for approval.enabled")
    q.add_argument("ids", nargs="+", help="step IDs (S5 includes S5a and S5b)")
    g = q.add_mutually_exclusive_group(required=True)
    g.add_argument("--start", action="store_true", help="the start of Step 2: the SCAN start, or the two NEB ends")
    g.add_argument("--guess", action="store_true", help="the TS guess: the SCAN maximum, or the NEB's climbing image")
    q.add_argument("--undo", action="store_true", help="take the approval back")
    q.add_argument("--note", help="a note kept with the approval")
    squeue_flag(q)
    q.set_defaults(func=cmd_approve)

    q = sub.add_parser("collect", help="Step 5: energies, profiles and product ratios -> results/")
    filters(q)
    squeue_flag(q)
    q.add_argument("--proton-transfers", choices=PROTON_TRANSFER_MODES,
                   help="proton transfers without a barrier in the network search: auto (in mechanism paths and "
                        "found automatically), path (only in mechanism paths) or steps (none: only through steps); "
                        "default: energies.proton_transfers in project.yaml")
    q.add_argument("--level", choices=("dft", "sp"),
                   help="energies to use: dft (G of the DFT frequency job) or sp (E of the single point + [G - E(el)] "
                        "of the DFT job); default: sp when single_point.enabled, else dft")
    q.set_defaults(func=cmd_collect)

    q = sub.add_parser("map", help="network map of the mechanisms -> maps/")
    filters(q)
    squeue_flag(q)
    q.add_argument("--status", action="store_true", help="colour by calculation progress")
    q.add_argument("--energies", action="store_true", help="add Gibbs energies where they are known")
    q.add_argument("--by-product", action="store_true", help="one map per product")
    q.add_argument("--colour-mechanisms", action="store_true", help="colour steps used by a single mechanism")
    q.add_argument("--no-names", action="store_true", help="IDs only (no species names)")
    q.add_argument("--format", default="svg,pdf", help="Graphviz formats to render (default svg,pdf)")
    q.add_argument("--direction", default="LR", choices=["LR", "TB"], help="left to right (default) or top to bottom")
    q.add_argument("--name", default="network", help="file name (default network)")
    q.add_argument("--out", default="maps", help="folder (default maps)")
    q.set_defaults(func=cmd_map)

    q = sub.add_parser("atoms", help="numbered atoms of a species, or the distance between two of them")
    q.add_argument("species")
    q.add_argument("pair", nargs="*", type=int, help="two atom numbers")
    q.add_argument("--optimised", action="store_true", help="use the optimised Step 1 structure")
    q.set_defaults(func=cmd_atoms)
    return ap


def main(argv=None):
    ap = build_parser()
    args = ap.parse_args(argv)
    if not getattr(args, "func", None):
        ap.print_help()
        return 0
    if getattr(args, "pair", None) and len(args.pair) != 2:
        _die("give two atom numbers (or none)")
    args.func(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
