#!/usr/bin/env python3
"""PFLOTRAN agent guardrail checker (style, registration, module DAG).

Validates:
  1. Formatting of changed Fortran/pFUnit files (.F90, .f90, .F, .f, .h, .pf),
     matching .gitlab/pre-check-pflotran.sh:
     - no tab characters, no trailing whitespace
     - compilable line length <= 132, measured exactly as
       src/python/check_line_length.py does (text before the first `!`,
       including the newline when the line has no `!`)
  2. Registration:
     - every src/pflotran/*.F90 (except program drivers and generated
       provenance) appears in pflotran_object_files.txt
     - every src/pflotran/unittests/test_*.pf (found on disk, because
       unittests/* is gitignored) is listed in get_unit_test_files() in
       src/python/util/source_files.py, and its module has an exact
       ADD_TEST_SUITE(<module>_suite) entry in unittests/testSuites.inc
  3. Lints on ADDED Fortran lines only (legacy code is not flagged):
     single-word elseif/endif/enddo; modern relational operators; PETSc types
     and booleans (HDF5/ISO_C kinds exempt); no `, dimension(...)`; no
     VecGetArrayF90; PETSC_NULL_<object> not assigned or compared; no goto,
     stop, optional, or `save` (including implicitly saved initialized local
     declarations); integer exponents; option%mycomm instead of
     MPI_COMM_WORLD/PETSC_COMM_WORLD; h5pset_*_mpio_f inside an active
     `#ifndef SERIAL_HDF5` block.
     Append `! precheck: ok` to a line to accept a deliberate exception.
  4. Module DAG (pflotran_dependencies.py test): exact `use` case, no cycles,
     and layer boundaries (pflotran_constants, util_obj, the pflotran_rxn
     groups, mode_aux_obj, mode_obj, mode_process_model_obj).

Usage:
  python3 .agents/scripts/precheck.py               # working tree vs. HEAD
  python3 .agents/scripts/precheck.py --base master # branch since merge-base
  python3 .agents/scripts/precheck.py --all         # all registered sources
  python3 .agents/scripts/precheck.py --hook        # Claude Code/Antigravity
                                                    # Stop hook (JSON stdio);
                                                    # branch since master
Requires only the Python 3.9+ standard library.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import traceback
from pathlib import Path

MAX_LINE_LENGTH = 132
FORTRAN_EXTS = {'.F90', '.f90', '.F', '.f', '.h', '.pf'}
STANDALONE_PROGRAMS = {
    'pflotran.F90',
    'pflotran_rxn.F90',
    'pflotran_derivative.F90',
    'pflotran_provenance.F90',
    'pflotran_no_provenance.F90',
}
# Tracked sources that are intentionally not built (not in
# pflotran_object_files.txt); reported only if they become registered.
KNOWN_UNREGISTERED = {
    'reaction_sandbox_pnnl_N.F90',
    'wipp_flow_derivative.F90',
}
# Files allowed to reference MPI_COMM_WORLD / PETSC_COMM_WORLD.  The last
# three are legacy uses; grid.F90
# (GridIndexToCellID) is a likely latent bug, not a pattern to copy.
WORLD_COMM_ALLOWED_FILES = {
    'communicator_aux.F90',
    'driver.F90',
    'factory_pflotran.F90',
    'logging.F90',
    'option.F90',
    'pflotran.F90',
    'pflotran_derivative.F90',
    'pflotran_rxn.F90',
    'grid.F90',
    'preconditioner_cpr.F90',
    'utility.F90',
}
RXN_ALLOWED_GROUPS = {'util_obj', 'shared_mode_aux_obj', 'chem_obj'}
# Known pre-existing cross-layer imports (object, dependency) that the layer
# checks would otherwise flag.  Do not add entries to silence new code.
LEGACY_LAYER_EXCEPTIONS = {
    ('utility.o', 'geometry.o'),                    # util_obj -> grid_obj
    ('material_aux.o', 'geomechanics_linear_aux.o'),  # shared aux -> geomech
}
MODE_AUX_FORBIDDEN_PREFIXES = (
    'patch.', 'realization_', 'pm_', 'pmc_', 'simulation_', 'factory_',
)
KERNEL_FORBIDDEN_PREFIXES = ('pmc_', 'simulation_', 'factory_')

OK_MARKER_RE = re.compile(r'!\s*precheck:\s*ok\b', re.IGNORECASE)
STRING_LITERAL_RE = re.compile(r"'([^']|'')*'|\"([^\"]|\"\")*\"")
HUNK_HEADER_RE = re.compile(r'^@@ -\d+(?:,\d+)? \+(\d+)(?:,\d+)? @@')

# Kinds required by HDF5 / ISO_C_BINDING interfaces (integer(HID_T) etc.)
NATIVE_KIND_EXEMPT = (
    r'(?!\s*\(\s*(?:kind\s*=\s*)?'
    r'(?:hid_t|hsize_t|hssize_t|size_t|off_t|haddr_t|c_\w+)\s*\))'
)
NATIVE_INTEGER_RE = re.compile(
    r'^\s*integer' + NATIVE_KIND_EXEMPT + r'\s*(::|,|\()', re.IGNORECASE
)
NATIVE_LOGICAL_RE = re.compile(r'^\s*logical\s*(::|,|\()', re.IGNORECASE)
USE_HDF5_RE = re.compile(r'^\s*use\s+hdf5\b', re.IGNORECASE | re.MULTILINE)

# (regex, message, f90_only)
DIFF_STYLE_RULES: list[tuple[re.Pattern[str], str, bool]] = [
    (
        re.compile(r'\b(else\s+if|end\s+if|end\s+do)\b', re.IGNORECASE),
        'use single-word `elseif`, `endif`, `enddo` (no space)',
        False,
    ),
    (
        # .eqv./.neqv. are REQUIRED for logicals and must not be flagged
        re.compile(r'\.(eq|ne|gt|lt|ge|le)\.', re.IGNORECASE),
        'use modern relational operators (`==`, `/=`, `>`, `<`, `>=`, `<=`)',
        False,
    ),
    (
        re.compile(r'\b(double\s+precision|real\s*\*\s*8)\b', re.IGNORECASE),
        'use `PetscReal` instead of `double precision` / `real*8`',
        True,
    ),
    (
        NATIVE_INTEGER_RE,
        'use `PetscInt` / `PetscMPIInt` instead of native `integer` '
        '(HDF5/ISO_C kinds such as `integer(HID_T)` are exempt)',
        True,
    ),
    (
        re.compile(r'\.(true|false)\.', re.IGNORECASE),
        'use `PETSC_TRUE` / `PETSC_FALSE` instead of `.true.` / `.false.`',
        True,
    ),
    (
        re.compile(r',\s*dimension\s*\(', re.IGNORECASE),
        'declare array bounds on the variable (`PetscReal :: a(6)`), '
        'not `, dimension(...)`',
        False,
    ),
    (
        re.compile(r'\bVec(Get|Restore)Array(Read)?F90\b', re.IGNORECASE),
        'use `VecGetArray` / `VecGetArrayRead` (no `F90` suffix)',
        True,
    ),
    (
        # PETSC_NULL_<object> is legitimate as a call argument; flag only
        # assignment, pointer assignment, and comparison
        re.compile(
            r'(?:(?<![<>/=])=>?|==|/=)\s*PETSC_NULL_'
            r'(?:VEC|MAT|DM|IS|KSP|SNES|PC|VIEWER|SCATTER|AO)\b'
            r'|\bPETSC_NULL_(?:VEC|MAT|DM|IS|KSP|SNES|PC|VIEWER|SCATTER|AO)'
            r'\s*(?:==|/=)',
            re.IGNORECASE,
        ),
        'use `PetscObjectNullify(obj)` / `PetscObjectIsNull(obj)` instead of '
        'assigning or comparing `PETSC_NULL_<object>`',
        True,
    ),
    (
        re.compile(r'\bgo\s*to\b', re.IGNORECASE),
        'do not introduce `goto`; restructure with block constructs',
        False,
    ),
    (
        re.compile(
            r'(?:^\s*|\)\s*)(?:error\s+)?stop\b(?!\s*(?:=|%|\())',
            re.IGNORECASE,
        ),
        'do not call `stop`; report errors with `PrintErrMsg(option)`',
        False,
    ),
    (
        re.compile(r',\s*optional\b|^\s*optional\b', re.IGNORECASE),
        'do not add `optional` arguments; use a generic `interface` instead',
        True,
    ),
    (
        re.compile(r',\s*save\b|^\s*save\b', re.IGNORECASE),
        'do not add `save` state (breaks re-entrancy for inversion and '
        'multirealization); mark read-only tables with `! precheck: ok`',
        True,
    ),
    (
        re.compile(
            r'\*\*\s*-?\d+(?:\.0*)?d0\b|\*\*\s*\(\s*-?\d+(?:\.0*)?d0\s*\)',
            re.IGNORECASE,
        ),
        'use integer exponents (`x**3`, not `x**3.d0`)',
        False,
    ),
]
NATIVE_LOGICAL_MSG = (
    'use `PetscBool` instead of native `logical` (exempt in files that '
    '`use hdf5`, where HDF5 interfaces require `logical`)'
)
IMPLICIT_SAVE_MSG = (
    'initialized local declaration is implicitly `save` (breaks '
    're-entrancy); assign it in executable code, or add `parameter` if it '
    'is a constant'
)
WORLD_COMM_RE = re.compile(
    r'\b(MPI_COMM_WORLD|PETSC_COMM_WORLD)\b', re.IGNORECASE
)
MPIO_CALL_RE = re.compile(r'\bh5pset_(dxpl|fapl)_mpio_f\b', re.IGNORECASE)

# Scope tracking for the implicit-save check
PROC_START_RE = re.compile(
    r'^\s*(?:(?:pure|elemental|impure|recursive|non_recursive|module)\s+'
    r'|(?:Petsc\w+|integer|real|logical|character|complex'
    r'|double\s+precision)(?:\s*\([^)]*\))?\s+'
    r'|(?:type|class)\s*\([^)]*\)\s+)*'
    r'(?:subroutine|function)\s+\w+',
    re.IGNORECASE,
)
PROC_END_RE = re.compile(r'^\s*end\s*(?:subroutine|function)\b|^\s*end\s*$',
                         re.IGNORECASE)
TYPE_START_RE = re.compile(
    r'^\s*type\s*(?:,[^:]*)?::\s*\w+|^\s*type\s+(?!is\b)\w+\s*$',
    re.IGNORECASE,
)
TYPE_END_RE = re.compile(r'^\s*end\s*type\b', re.IGNORECASE)
DECL_RE = re.compile(
    r'^\s*(?:Petsc\w+|integer|real|logical|character|complex'
    r'|double\s+precision|type\s*\([^)]*\)|class\s*\([^)]*\))'
    r'(?P<attrs>[^:!]*)::(?P<rest>.*)$',
    re.IGNORECASE,
)
INITIALIZER_RE = re.compile(r'(?<![=<>/])=(?![=>])')


def find_repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def run_git(repo_root: Path, args: list[str]) -> str:
    proc = subprocess.run(
        ['git'] + args,
        cwd=repo_root,
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f'git {" ".join(args)} failed: {proc.stderr.strip()}'
        )
    return proc.stdout


def resolve_diff_ref(repo_root: Path, base: str | None) -> str:
    """Return HEAD, or the merge-base of `base` and HEAD for --base.

    A bare branch name falls back to `origin/<base>`, because single-branch
    clones and CI checkouts often have no local `master`.
    """
    if not base:
        return 'HEAD'
    try:
        return run_git(repo_root, ['merge-base', base, 'HEAD']).strip()
    except RuntimeError as first_error:
        if '/' in base:
            raise
        try:
            return run_git(
                repo_root, ['merge-base', f'origin/{base}', 'HEAD']
            ).strip()
        except RuntimeError:
            raise first_error from None


def hook_base(repo_root: Path) -> str | None:
    """Base for the Stop hook: master, so commits made in the turn count.

    Uses the merge-base with master or origin/master nearest HEAD, so a
    stale local master does not pull in upstream commits after a rebase.
    Returns None (check against HEAD) when neither exists or HEAD is on
    master or maint/*.
    """
    try:
        branch = run_git(repo_root, ['rev-parse', '--abbrev-ref', 'HEAD'])
    except RuntimeError:
        return None
    branch = branch.strip()
    if branch == 'master' or branch.startswith('maint/'):
        return None
    best: tuple[int, str] | None = None
    for ref in ('master', 'origin/master'):
        try:
            base = run_git(repo_root, ['merge-base', ref, 'HEAD']).strip()
            count = int(run_git(
                repo_root, ['rev-list', '--count', f'{base}..HEAD']))
        except (RuntimeError, ValueError):
            continue
        if best is None or count < best[0]:
            best = (count, base)
    return best[1] if best else None


def get_ignored_unit_tests(repo_root: Path) -> list[str]:
    """Untracked test_*.pf files hidden by `src/pflotran/unittests/*`."""
    out = run_git(
        repo_root,
        ['ls-files', '--others', '--ignored', '--exclude-standard', '--',
         'src/pflotran/unittests/test_*.pf'],
    )
    return [ln.strip() for ln in out.splitlines() if ln.strip()]


def get_changed_files(
    repo_root: Path, diff_ref: str
) -> tuple[list[Path], set[Path]]:
    """Files changed relative to diff_ref (plus untracked and ignored tests).

    Returns (changed, untracked).  Deleted files are skipped.
    """
    rel_paths: list[str] = []
    untracked_rel: set[str] = set()

    out = run_git(repo_root, ['status', '--porcelain', '-uall'])
    for raw in out.splitlines():
        if len(raw) < 4:
            continue
        status = raw[:2]
        if 'D' in status:
            continue
        rel = raw[3:].strip()
        if ' -> ' in rel:
            rel = rel.split(' -> ', 1)[1].strip()
        rel = rel.strip('"')
        rel_paths.append(rel)
        if status == '??':
            untracked_rel.add(rel)

    if diff_ref != 'HEAD':
        out = run_git(
            repo_root, ['diff', '--name-only', '--diff-filter=d', diff_ref]
        )
        rel_paths.extend(ln.strip() for ln in out.splitlines() if ln.strip())

    for rel in get_ignored_unit_tests(repo_root):
        rel_paths.append(rel)
        untracked_rel.add(rel)

    changed: list[Path] = []
    untracked: set[Path] = set()
    seen: set[str] = set()
    for rel in rel_paths:
        if rel in seen:
            continue
        seen.add(rel)
        full = repo_root / rel
        if full.is_file():
            changed.append(full)
            if rel in untracked_rel:
                untracked.add(full)
    return changed, untracked


def strip_fortran_strings_and_comments(raw_line: str) -> str:
    without_strings = STRING_LITERAL_RE.sub("''", raw_line.rstrip('\r\n'))
    return without_strings.split('!', 1)[0]


def get_added_lines_for_file(
    filepath: Path, repo_root: Path, is_untracked: bool, diff_ref: str
) -> list[tuple[int, str]]:
    if is_untracked:
        try:
            text = filepath.read_text(encoding='utf-8', errors='replace')
        except OSError:
            return []
        return list(enumerate(text.splitlines(), start=1))

    rel = filepath.relative_to(repo_root)
    proc = subprocess.run(
        ['git', 'diff', diff_ref, '--unified=0', '--', str(rel)],
        cwd=repo_root,
        capture_output=True,
        text=True,
        check=False,
    )
    added: list[tuple[int, str]] = []
    cur_line = 0
    for raw in proc.stdout.splitlines():
        if raw.startswith('@@'):
            m = HUNK_HEADER_RE.match(raw)
            if m:
                cur_line = int(m.group(1))
            continue
        if raw.startswith('+++') or raw.startswith('---'):
            continue
        if raw.startswith('+'):
            added.append((cur_line, raw[1:]))
            cur_line += 1
        elif not raw.startswith('-') and not raw.startswith('\\'):
            cur_line += 1
    return added


def serial_hdf5_guarded_lines(lines: list[str]) -> set[int]:
    """1-based line numbers compiled only when SERIAL_HDF5 is NOT defined."""
    guarded: set[int] = set()
    # each entry: 'active' (parallel-only branch), 'inactive', or 'other'
    stack: list[str] = []
    ifndef_re = re.compile(r'^\s*#\s*ifndef\s+SERIAL_HDF5\b')
    ifdef_re = re.compile(r'^\s*#\s*ifdef\s+SERIAL_HDF5\b')
    if_not_defined_re = re.compile(
        r'^\s*#\s*if\s+!\s*defined\s*\(?\s*SERIAL_HDF5\b'
    )
    if_re = re.compile(r'^\s*#\s*if')
    else_re = re.compile(r'^\s*#\s*el(se|if)\b')
    endif_re = re.compile(r'^\s*#\s*endif\b')
    for idx, line in enumerate(lines, start=1):
        if ifndef_re.match(line) or if_not_defined_re.match(line):
            stack.append('active')
        elif ifdef_re.match(line):
            stack.append('inactive')
        elif if_re.match(line):
            stack.append('other')
        elif else_re.match(line):
            if stack and stack[-1] == 'active':
                stack[-1] = 'inactive'
            elif stack and stack[-1] == 'inactive':
                stack[-1] = 'active'
        elif endif_re.match(line):
            if stack:
                stack.pop()
        elif 'active' in stack:
            guarded.add(idx)
    return guarded


def local_declaration_lines(lines: list[str]) -> set[int]:
    """1-based line numbers inside a procedure but not a derived type."""
    local: set[int] = set()
    proc_depth = 0
    type_depth = 0
    for idx, raw in enumerate(lines, start=1):
        code = strip_fortran_strings_and_comments(raw)
        if TYPE_END_RE.match(code):
            type_depth = max(0, type_depth - 1)
        elif PROC_END_RE.match(code):
            proc_depth = max(0, proc_depth - 1)
        elif TYPE_START_RE.match(code):
            type_depth += 1
        elif PROC_START_RE.match(code):
            proc_depth += 1
        elif proc_depth > 0 and type_depth == 0:
            local.add(idx)
    return local


def is_implicit_save(code: str) -> bool:
    m = DECL_RE.match(code)
    if not m:
        return False
    attrs = m.group('attrs').lower()
    if 'parameter' in attrs or re.search(r'\bsave\b', attrs):
        return False
    return bool(INITIALIZER_RE.search(m.group('rest')))


def summarize(rel: Path, msg: str, lines: list[int]) -> str:
    sample = ', '.join(map(str, lines[:6]))
    more = f' (+{len(lines) - 6} more)' if len(lines) > 6 else ''
    return f'{rel}: line(s) {sample}{more}: {msg}'


def check_added_lines_style(
    filepath: Path, repo_root: Path, is_untracked: bool, diff_ref: str
) -> list[str]:
    if filepath.suffix not in {'.F90', '.f90', '.pf'}:
        return []
    added_lines = get_added_lines_for_file(
        filepath, repo_root, is_untracked, diff_ref
    )
    if not added_lines:
        return []
    try:
        full_lines = filepath.read_text(
            encoding='utf-8', errors='replace'
        ).splitlines()
    except OSError:
        full_lines = []

    rel = filepath.relative_to(repo_root)
    is_f90 = filepath.suffix in {'.F90', '.f90'}
    uses_hdf5 = bool(USE_HDF5_RE.search('\n'.join(full_lines)))
    local_lines = local_declaration_lines(full_lines) if is_f90 else set()
    guarded_lines: set[int] | None = None
    world_comm_ok = filepath.name in WORLD_COMM_ALLOWED_FILES
    violations: dict[str, list[int]] = {}

    def flag(msg: str, lineno: int) -> None:
        violations.setdefault(msg, []).append(lineno)

    for lineno, raw_line in added_lines:
        stripped = raw_line.lstrip()
        if not stripped or stripped[0] in '!#@':
            continue
        if OK_MARKER_RE.search(raw_line):
            continue
        code = strip_fortran_strings_and_comments(raw_line)
        if not code.strip():
            continue

        for pattern, msg, f90_only in DIFF_STYLE_RULES:
            if f90_only and not is_f90:
                continue
            if pattern.search(code):
                flag(msg, lineno)
        if not is_f90:
            continue

        if NATIVE_LOGICAL_RE.search(code) and not uses_hdf5:
            flag(NATIVE_LOGICAL_MSG, lineno)
        if lineno in local_lines and is_implicit_save(code):
            flag(IMPLICIT_SAVE_MSG, lineno)
        if not world_comm_ok and WORLD_COMM_RE.search(code):
            flag('use `option%mycomm` instead of `MPI_COMM_WORLD` / '
                 '`PETSC_COMM_WORLD`', lineno)
        if MPIO_CALL_RE.search(code):
            if guarded_lines is None:
                guarded_lines = serial_hdf5_guarded_lines(full_lines)
            if lineno not in guarded_lines:
                flag('place parallel HDF5 `h5pset_*_mpio_f` calls inside an '
                     '`#ifndef SERIAL_HDF5` block', lineno)

    return [summarize(rel, msg, lns) for msg, lns in violations.items()]


def check_unit_test_registration(repo_root: Path) -> list[str]:
    errors: list[str] = []
    utest_dir = repo_root / 'src' / 'pflotran' / 'unittests'
    suites_inc = utest_dir / 'testSuites.inc'
    source_files_py = repo_root / 'src' / 'python' / 'util' / 'source_files.py'
    if not (utest_dir.is_dir() and suites_inc.is_file()
            and source_files_py.is_file()):
        return errors

    suites_text = suites_inc.read_text(encoding='utf-8', errors='replace')
    registered_suites = {
        s.lower() for s in
        re.findall(r'^\s*ADD_TEST_SUITE\(\s*(\w+)\s*\)', suites_text, re.M)
    }
    src_py_text = source_files_py.read_text(encoding='utf-8', errors='replace')
    module_re = re.compile(r'^\s*module\s+(?!procedure\b)(\w+)',
                           re.IGNORECASE | re.MULTILINE)

    # Glob the disk: unittests/* is gitignored, so new tests are invisible to
    # `git status` until force-added.
    for pf in sorted(utest_dir.glob('test_*.pf')):
        rel_pf = f'unittests/{pf.name}'
        if not re.search(r"""['"]""" + re.escape(rel_pf) + r"""['"]""",
                         src_py_text):
            errors.append(
                f'src/pflotran/{rel_pf}: missing from get_unit_test_files() '
                'in src/python/util/source_files.py.'
            )
        m = module_re.search(
            pf.read_text(encoding='utf-8', errors='replace')
        )
        if not m:
            errors.append(f'src/pflotran/{rel_pf}: no `module` statement.')
            continue
        suite = f'{m.group(1)}_suite'
        if suite.lower() not in registered_suites:
            errors.append(
                f'src/pflotran/{rel_pf}: add `ADD_TEST_SUITE({suite})` to '
                'src/pflotran/unittests/testSuites.inc.'
            )
    return errors


def parse_object_groups(obj_file: Path) -> dict[str, set[str]]:
    groups: dict[str, set[str]] = {}
    current_group = None
    var_re = re.compile(r'^([A-Za-z0-9_]+)\s*=\s*(.*)$')
    obj_re = re.compile(r'\$\{common_src\}([A-Za-z0-9_]+\.o)')

    for raw in obj_file.read_text(encoding='utf-8', errors='replace').splitlines():
        line = raw.split('#', 1)[0].strip()
        if not line:
            current_group = None
            continue
        m = var_re.match(line)
        if m:
            current_group = m.group(1)
            groups.setdefault(current_group, set())
            line = m.group(2)
        if current_group:
            for obj in obj_re.findall(line):
                groups[current_group].add(obj)
            if not line.endswith('\\'):
                current_group = None
    return groups


def get_tracked_top_level_sources(repo_root: Path) -> list[Path]:
    out = run_git(repo_root, ['ls-files', '--', 'src/pflotran/*.F90'])
    src_dir = repo_root / 'src' / 'pflotran'
    files = []
    for rel in out.splitlines():
        p = repo_root / rel.strip()
        if p.parent == src_dir and p.is_file():
            files.append(p)
    return files


def get_all_source_files(
    repo_root: Path, groups: dict[str, set[str]]
) -> list[Path]:
    files: list[Path] = []
    src_dir = repo_root / 'src' / 'pflotran'
    all_objs = set().union(*groups.values())
    for obj in sorted(all_objs):
        if obj == 'pflotran_provenance.o':
            continue
        f90 = src_dir / obj.replace('.o', '.F90')
        if f90.is_file():
            files.append(f90)
    for prog in ('pflotran.F90', 'pflotran_rxn.F90', 'pflotran_derivative.F90'):
        p = src_dir / prog
        if p.is_file():
            files.append(p)
    utest_dir = src_dir / 'unittests'
    if utest_dir.is_dir():
        files.extend(sorted(utest_dir.glob('*.pf')))
    return files


def check_source_registration(
    files: list[Path], repo_root: Path, registered_objs: set[str]
) -> list[str]:
    errors: list[str] = []
    src_dir = (repo_root / 'src' / 'pflotran').resolve()
    for f in files:
        if f.suffix != '.F90' or f.parent.resolve() != src_dir:
            continue
        if f.name in STANDALONE_PROGRAMS or f.name in KNOWN_UNREGISTERED:
            continue
        if f.stem + '.o' not in registered_objs:
            errors.append(
                f'src/pflotran/{f.name}: not registered in '
                'src/pflotran/pflotran_object_files.txt '
                '(see .agents/skills/add-source-file/SKILL.md).'
            )
    return errors


def check_file_formatting(filepath: Path, repo_root: Path) -> list[str]:
    """Mirror .gitlab/pre-check-pflotran.sh (tabs, whitespace, length)."""
    rel = filepath.relative_to(repo_root)
    errors: list[str] = []
    tab_lines: list[int] = []
    ws_lines: list[int] = []
    long_lines: list[tuple[int, int]] = []

    try:
        lines = filepath.read_text(
            encoding='utf-8', errors='replace'
        ).splitlines(keepends=True)
    except OSError as exc:
        return [f'{rel}: unable to read file ({exc})']

    for idx, raw_line in enumerate(lines, start=1):
        body = raw_line.rstrip('\n')
        if '\t' in body:
            tab_lines.append(idx)
        if body != body.rstrip():
            ws_lines.append(idx)
        # check_line_length.py measures len(line.split('!')[0]) on the raw
        # line, so the newline counts when there is no `!` (131 visible max)
        code_len = len(raw_line.split('!', 1)[0])
        if code_len > MAX_LINE_LENGTH:
            long_lines.append((idx, len(body.split('!', 1)[0])))

    if tab_lines:
        errors.append(summarize(rel, 'tab character(s) (use spaces)',
                                tab_lines))
    if ws_lines:
        errors.append(summarize(rel, 'trailing whitespace', ws_lines))
    if long_lines:
        sample = ', '.join(f'{ln} ({n} chars)' for ln, n in long_lines[:5])
        more = (f' (+{len(long_lines) - 5} more)'
                if len(long_lines) > 5 else '')
        errors.append(
            f'{rel}: compilable line length > {MAX_LINE_LENGTH} (CI counts '
            'the newline when a line has no `!`) at line(s) '
            f'{sample}{more}'
        )
    return errors


def parse_dependencies_tmp(dep_file: Path) -> dict[str, set[str]]:
    """Parse make-style dependencies, merging BOTH ifdef/else branches.

    pflotran_dependencies.py wraps targets whose dependencies differ for
    pflotran_rxn in `ifdef PFLOTRAN_RXN_FLAG ... else ... endif`; the union
    is the conservative graph for cycle and layer checks.
    """
    deps: dict[str, set[str]] = {}
    current_target: str | None = None

    for raw in dep_file.read_text(encoding='utf-8', errors='replace').splitlines():
        stripped = raw.strip()
        if (stripped.startswith('ifdef ') or stripped.startswith('ifndef ')
                or stripped in ('else', 'endif')):
            current_target = None
            continue
        if not stripped or stripped.startswith('#'):
            continue
        if ':' in stripped and current_target is None:
            lhs, rhs = stripped.split(':', 1)
            current_target = lhs.strip()
            deps.setdefault(current_target, set())
            deps[current_target].update(rhs.replace('\\', ' ').split())
        elif current_target:
            deps[current_target].update(stripped.replace('\\', ' ').split())
        if not stripped.endswith('\\'):
            current_target = None
    return deps


def detect_cycle(deps: dict[str, set[str]]) -> list[str] | None:
    state: dict[str, int] = {}  # 0=unvisited, 1=visiting, 2=done
    stack: list[str] = []

    def dfs(node: str) -> list[str] | None:
        state[node] = 1
        stack.append(node)
        for nbr in sorted(deps.get(node, ())):
            st = state.get(nbr, 0)
            if st == 1:
                return stack[stack.index(nbr):] + [nbr]
            if st == 0:
                cyc = dfs(nbr)
                if cyc:
                    return cyc
        stack.pop()
        state[node] = 2
        return None

    sys.setrecursionlimit(max(sys.getrecursionlimit(), 10000))
    for node in sorted(deps):
        if state.get(node, 0) == 0:
            cyc = dfs(node)
            if cyc:
                return cyc
    return None


def illegal_deps(
    obj: str, deps: dict[str, set[str]], bad: set[str] | None = None,
    allowed: set[str] | None = None, prefixes: tuple[str, ...] = (),
) -> list[str]:
    out = []
    for dep in deps.get(obj, set()):
        if (obj, dep) in LEGACY_LAYER_EXCEPTIONS:
            continue
        if allowed is not None and dep not in allowed:
            out.append(dep)
        elif prefixes and dep.startswith(prefixes):
            out.append(dep)
        elif bad is not None and dep in bad:
            out.append(dep)
    return sorted(set(out))


def check_layers(
    deps: dict[str, set[str]], groups: dict[str, set[str]]
) -> list[str]:
    errors: list[str] = []
    const_deps = sorted(deps.get('pflotran_constants.o', set()))
    if const_deps:
        errors.append(
            'Hierarchy violation (Layer 0): pflotran_constants.o must have no '
            f'PFLOTRAN dependencies, found {", ".join(const_deps)}.'
        )

    util_objs = groups.get('util_obj', set())
    for obj in sorted(util_objs):
        bad = illegal_deps(obj, deps, allowed=util_objs)
        if bad:
            errors.append(
                f'Hierarchy violation (Layer 1) in {obj} (util_obj): imports '
                f'higher-layer module(s) {", ".join(bad)}.'
            )

    rxn_objs: set[str] = set()
    for grp in RXN_ALLOWED_GROUPS:
        rxn_objs.update(groups.get(grp, set()))
    for grp in sorted(RXN_ALLOWED_GROUPS - {'util_obj'}):
        for obj in sorted(groups.get(grp, set())):
            bad = illegal_deps(obj, deps, allowed=rxn_objs)
            if bad:
                errors.append(
                    f'Hierarchy violation (Layer 2) in {obj} ({grp}): imports '
                    f'{", ".join(bad)} outside '
                    f'{", ".join(sorted(RXN_ALLOWED_GROUPS))}, which breaks '
                    '`libpflotranchem.a` / `pflotran_rxn`.'
                )

    for obj in sorted(groups.get('mode_aux_obj', set())):
        bad = illegal_deps(obj, deps, prefixes=MODE_AUX_FORBIDDEN_PREFIXES)
        if bad:
            errors.append(
                f'Hierarchy violation (Layer 3) in {obj} (mode_aux_obj): '
                f'must not import {", ".join(bad)}.'
            )

    for grp, layer in (('mode_obj', 4), ('mode_process_model_obj', 5)):
        for obj in sorted(groups.get(grp, set())):
            bad = illegal_deps(obj, deps, prefixes=KERNEL_FORBIDDEN_PREFIXES)
            if bad:
                errors.append(
                    f'Hierarchy violation (Layer {layer}) in {obj} ({grp}): '
                    f'must not import pmc_/simulation_/factory_ module(s) '
                    f'{", ".join(bad)}; only factories wire these together.'
                )
    return errors


def check_dependencies_and_hierarchy(
    repo_root: Path, groups: dict[str, set[str]]
) -> list[str]:
    errors: list[str] = []
    src_dir = repo_root / 'src' / 'pflotran'
    tmp_dep = src_dir / 'pflotran_dependencies.tmp'
    env = dict(os.environ, PFLOTRAN_DIR=str(repo_root))

    try:
        proc = subprocess.run(
            [sys.executable, '../python/pflotran_dependencies.py', 'test'],
            cwd=src_dir,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        combined = (proc.stdout or '') + '\n' + (proc.stderr or '')
        if proc.returncode != 0 or 'ERROR:' in combined:
            tail = [ln for ln in combined.splitlines() if ln.strip()][-8:]
            errors.append(
                'Module dependency / case-sensitivity check failed (`use '
                '<Module>` must match the declared case):\n  '
                + '\n  '.join(tail)
            )
            return errors

        if tmp_dep.is_file():
            deps = parse_dependencies_tmp(tmp_dep)
            cycle = detect_cycle(deps)
            if cycle:
                errors.append(
                    'Circular Fortran module dependency: ' + ' -> '.join(cycle)
                )
            errors.extend(check_layers(deps, groups))
    finally:
        if tmp_dep.exists():
            try:
                tmp_dep.unlink()
            except OSError:
                pass
    return errors


def run_checks(check_all: bool, base: str | None = None) -> list[str]:
    repo_root = find_repo_root()
    obj_file = repo_root / 'src' / 'pflotran' / 'pflotran_object_files.txt'
    groups = parse_object_groups(obj_file)
    registered_objs = set().union(*groups.values())
    diff_ref = resolve_diff_ref(repo_root, base)

    errors: list[str] = []
    changed, untracked = get_changed_files(repo_root, diff_ref)
    changed_fortran = [
        f for f in changed
        if f.suffix in FORTRAN_EXTS and '.deprecated' not in f.parts
    ]

    if check_all:
        target_files = get_all_source_files(repo_root, groups)
        target_files += [f for f in changed_fortran if f not in target_files]
        registration_files = (get_tracked_top_level_sources(repo_root)
                              + changed_fortran)
        should_check_dag = True
        should_check_utest_reg = True
    else:
        target_files = changed_fortran
        registration_files = changed_fortran
        should_check_dag = bool(target_files) or any(
            f.name in {'pflotran_object_files.txt', 'pflotran_dependencies.py',
                       'source_files.py'}
            for f in changed
        )
        should_check_utest_reg = any(
            f.suffix == '.pf' or f.name in {'testSuites.inc', 'source_files.py'}
            for f in changed
        )

    errors.extend(
        check_source_registration(registration_files, repo_root,
                                  registered_objs)
    )
    if should_check_utest_reg:
        errors.extend(check_unit_test_registration(repo_root))
    for f in target_files:
        errors.extend(check_file_formatting(f, repo_root))
    for f in changed_fortran:
        errors.extend(
            check_added_lines_style(f, repo_root, f in untracked, diff_ref)
        )
    if should_check_dag:
        errors.extend(check_dependencies_and_hierarchy(repo_root, groups))

    # de-duplicate while preserving order
    return list(dict.fromkeys(errors))


def format_hook_reason(errors: list[str]) -> str:
    bullets = '\n'.join(f'- {e}' for e in errors[:15])
    if len(errors) > 15:
        bullets += f'\n- ... ({len(errors) - 15} more)'
    return (
        'PFLOTRAN guardrail pre-check failed. Fix these issues before '
        'finishing (append `! precheck: ok` only for a deliberate, '
        'justified exception):\n' + bullets
    )


def allow_stop_after_crash(is_claude: bool) -> int:
    """Fail open, but say so. A bare allow looks like a clean pass.

    Claude Code's Stop schema accepts only decision "block"; a warning to
    the user goes in top-level `systemMessage`.  Antigravity takes
    decision "allow".  The traceback goes to stderr either way.
    """
    tb_lines = traceback.format_exc().strip().splitlines()
    summary = tb_lines[-1] if tb_lines else 'unknown error'
    message = 'precheck crashed; the stop is allowed. ' + summary
    print('precheck.py hook error (allowing stop):', file=sys.stderr)
    traceback.print_exc(file=sys.stderr)
    if is_claude:
        print(json.dumps({'systemMessage': message}))
    else:
        print(json.dumps({'decision': 'allow', 'reason': message}))
    return 0


# agy sends NO_TOOL_CALL for a normal completion; the public docs say
# model_stop.
ANTIGRAVITY_GATED_REASONS = {'NO_TOOL_CALL', 'model_stop'}


def antigravity_continued(payload: dict) -> bool:
    """True once a Stop hook has already continued this user turn.

    agy 1.5.13 leaves `continuationActive` false during those continuations,
    but `executionNum` counts them and resets to 0 on each user turn.
    """
    if payload.get('continuationActive'):
        return True
    try:
        return int(payload.get('executionNum') or 0) >= 1
    except (TypeError, ValueError):
        return True


def run_hook_mode() -> int:
    """Stop hook for Claude Code and Antigravity.

    Checks the branch since master (see hook_base), so a commit made during
    the turn is still checked.
    Claude Code: print {"decision": "block", "reason": ...} to continue the
    turn; `stop_hook_active` means we already forced one continuation.
    Antigravity: print {"decision": "continue", ...}; gate only a normal
    completion with no background work running, once per user turn (see
    antigravity_continued).  Both loop guards stop an
    unfixable violation from trapping the agent.  A crash allows the stop
    and says so: {"systemMessage": ...} for Claude, {"decision": "allow",
    "reason": ...} for Antigravity.
    """
    try:
        raw_stdin = sys.stdin.read()
        payload = json.loads(raw_stdin) if raw_stdin.strip() else {}
    except Exception:
        # No payload to inspect; Claude Code sets CLAUDE_PROJECT_DIR.
        return allow_stop_after_crash('CLAUDE_PROJECT_DIR' in os.environ)

    is_claude = (payload.get('hook_event_name') == 'Stop'
                 or 'stop_hook_active' in payload
                 or ('terminationReason' not in payload
                     and 'CLAUDE_PROJECT_DIR' in os.environ))

    if is_claude:
        if payload.get('stop_hook_active'):
            return 0
        try:
            errors = run_checks(check_all=False,
                                base=hook_base(find_repo_root()))
        except Exception:
            return allow_stop_after_crash(is_claude=True)
        if errors:
            print(json.dumps({'decision': 'block',
                              'reason': format_hook_reason(errors)}))
        return 0

    term_reason = payload.get('terminationReason', '')
    if (term_reason not in ANTIGRAVITY_GATED_REASONS
            or not payload.get('fullyIdle', True)
            or antigravity_continued(payload)):
        print(json.dumps({'decision': 'allow'}))
        return 0
    try:
        errors = run_checks(check_all=False,
                            base=hook_base(find_repo_root()))
    except Exception:
        return allow_stop_after_crash(is_claude=False)
    if errors:
        print(json.dumps({'decision': 'continue',
                          'reason': format_hook_reason(errors)}))
    else:
        print(json.dumps({'decision': 'allow'}))
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(
        description='Run PFLOTRAN style, registration, and module-DAG '
                    'guardrail checks.'
    )
    scope = parser.add_mutually_exclusive_group()
    scope.add_argument(
        '--all',
        action='store_true',
        help='Check formatting and registration of all registered sources '
             '(diff lints still cover only changed lines).',
    )
    scope.add_argument(
        '--base',
        metavar='REF',
        help='Check everything changed since the merge-base of REF and HEAD, '
             'plus the working tree (e.g. --base master; a bare branch '
             'name falls back to origin/REF).',
    )
    scope.add_argument(
        '--hook',
        action='store_true',
        help='Run as a Claude Code or Antigravity Stop hook (JSON stdin/stdout).',
    )
    args = parser.parse_args()

    if args.hook:
        return run_hook_mode()

    try:
        errors = run_checks(check_all=args.all, base=args.base)
    except RuntimeError as exc:
        print(f'precheck.py: {exc}', file=sys.stderr)
        return 2
    if errors:
        print('PFLOTRAN guardrail check FAILED:\n', file=sys.stderr)
        for err in errors:
            print(f'  * {err}', file=sys.stderr)
        return 1

    if args.all:
        desc = 'all registered files + module DAG'
    elif args.base:
        desc = f'changes since merge-base with {args.base} + module DAG'
    else:
        desc = 'working-tree changes + module DAG'
    print(f'PFLOTRAN guardrail check passed ({desc}).')
    return 0


if __name__ == '__main__':
    sys.exit(main())
