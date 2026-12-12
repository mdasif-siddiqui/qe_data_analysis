"""Find, validate and download pseudopotentials."""
from __future__ import annotations

import os
import re
import shutil
import urllib.error
import urllib.request
from pathlib import Path

LIBRARY = Path(__file__).resolve().parent.parent / "pseudo_library"
QE_URL = "https://pseudopotentials.quantum-espresso.org/upf_files/{name}"


NAME_RE = re.compile(r"^[A-Za-z0-9][\w.+\-]{0,120}$")


def safe_name(name: str) -> str:
    """Pseudopotential file name without any directory part; rejects odd names."""
    base = str(name)
    if not NAME_RE.match(base):  # no directory parts: QE would follow them relative to pseudo_dir
        raise ValueError(f"Invalid pseudopotential file name: {name!r}")
    return base


def is_valid_upf(path: Path) -> tuple[bool, str]:
    try:
        head = path.read_bytes()[:4000].decode("utf-8", "replace")
    except OSError as e:
        return False, str(e)
    low = head.lower()
    if "<html" in low or "<!doctype" in low:
        return False, "file is an HTML page (failed download), not a pseudopotential"
    if "<upf" in low or "<pp_info" in low or "<pp_header" in low:
        return True, "ok"
    return False, "file does not look like a UPF pseudopotential"


def z_valence(path: Path) -> float | None:
    txt = path.read_text(errors="replace")[:200000]
    m = re.search(r'z_valence\s*=\s*"\s*([-+0-9.eEdD]+)', txt)
    if m:
        return float(m.group(1).lower().replace("d", "e"))
    m = re.search(r"([-+0-9.eE]+)\s+Z valence", txt)
    if m:
        return float(m.group(1))
    return None


def search_dirs(extra: list[Path] | None = None) -> list[Path]:
    dirs = list(extra or [])
    dirs.append(LIBRARY)
    for env in ("ESPRESSO_PSEUDO",):
        if os.environ.get(env):
            dirs.append(Path(os.environ[env]))
    dirs.append(Path.home() / "espresso" / "pseudo")
    return [d for d in dirs if d.is_dir()]


def find(name: str, extra: list[Path] | None = None) -> Path | None:
    try:
        name = safe_name(name)
    except ValueError:
        return None
    for d in search_dirs(extra):
        p = d / name
        if p.is_file() and is_valid_upf(p)[0]:
            return p
    return None


_online: dict[str, bool] = {}


def exists_online(name: str) -> bool | None:
    """True/False if the QE library has the file; None if it cannot be reached (offline)."""
    if name in _online:
        return _online[name]
    req = urllib.request.Request(QE_URL.format(name=name), method="HEAD", headers={"User-Agent": "qe-studio"})
    try:
        with urllib.request.urlopen(req, timeout=15) as r:
            ok = r.status == 200
    except urllib.error.HTTPError:
        ok = False
    except (urllib.error.URLError, TimeoutError, OSError):
        return None
    _online[name] = ok
    return ok


# PSlibrary names: <El>.[rel-]<functional>-[<valence tag>-]<type>_psl.<version>.UPF, e.g. Te.pbe-n-kjpaw_psl.1.0.0.UPF
PSL_RE = re.compile(r"^([A-Z][a-z]?)\.(rel-)?([a-z]+)-(?:([a-z]+)-)?(kjpaw|rrkjus|nc|mt|van)_psl\.([\d.]+)\.UPF$", re.I)
PSL_TAGS = ["n", "dn", "spn", "spdn", "s", "sl", "nl", "dnl", "spnl", "spdnl", "sp", "spl", ""]
PSL_VERSIONS = ["1.0.0", "0.3.1", "0.2.2", "0.2.1", "0.2", "0.1"]


def alternatives(name: str) -> list[str]:
    """PSlibrary files of the same element, functional, relativistic treatment and type (PAW / ultrasoft) as
    `name`, nearest first: the same library version with another valence tag (1.0.0 is the most tested and
    matches the other elements of an input), then the same tag in older versions, then anything else."""
    m = PSL_RE.match(name)
    if not m:
        return generic_alternatives(name)
    el, rel, func, tag, kind, ver = m.groups()
    rel, tag = rel or "", tag or ""

    def mk(t, v):
        return f"{el}.{rel}{func}-{t + '-' if t else ''}{kind}_psl.{v}.UPF"
    out = [mk(t, ver) for t in PSL_TAGS if t != tag]
    out += [mk(tag, v) for v in PSL_VERSIONS if v != ver]
    out += [mk(t, v) for v in PSL_VERSIONS for t in PSL_TAGS]
    return list(dict.fromkeys(n for n in out if n != name))


GENERIC_RE = re.compile(r"^([A-Z][a-z]?)(?=[._\-]|\d|$)")
FUNC_WORDS = [("pbesol", "pbesol"), ("pbe", "pbe"), ("blyp", "blyp"), ("pw91", "pw91"),
              ("lda", "pz"), ("pz", "pz")]


def generic_alternatives(name: str) -> list[str]:
    """PSlibrary 1.0.0 files for a hand-written name such as Te_PBE.UPF or C.pbe.UPF: the element is read from the
    start of the name, the functional from words in it (PBE when none) and the type from paw / us / rrkjus (PAW
    when none, as PSlibrary PAW sets are complete and accurate). Norm-conserving names (nc, oncv, sg15) get none:
    PSlibrary has few of them and a PAW file would change the cutoffs the input was written for."""
    m = GENERIC_RE.match(name)
    if not m:
        return []
    el, low = m.group(1), name.lower()
    if any(w in low for w in ("oncv", "sg15", "nc", "hgh", "gth")):
        return []
    func = next((f for w, f in FUNC_WORDS if w in low), "pbe")
    kind = "rrkjus" if ("rrkjus" in low or "us" in low.replace("pbesol", "")) and "paw" not in low else "kjpaw"
    rel = "rel-" if "rel" in low else ""
    return [f"{el}.{rel}{func}-{t + '-' if t else ''}{kind}_psl.{v}.UPF" for v in PSL_VERSIONS for t in PSL_TAGS]


def find_replacement(name: str) -> str | None:
    """The nearest existing alternative to a pseudopotential name the QE library does not have: one already in
    QE Studio's library first, else the first that exists online."""
    alts = alternatives(name)
    for a in alts:
        if find(a):
            return a
    for a in alts:
        if exists_online(a):
            return a
    return None


def element_of(path: Path) -> str | None:
    txt = path.read_text(errors="replace")[:20000]
    m = re.search(r'element\s*=\s*"\s*([A-Z][a-z]?)\s*"', txt) or re.search(r"^\s*([A-Z][a-z]?)\s+Element", txt, re.M)
    if m:
        return m.group(1)
    m = GENERIC_RE.match(path.name)
    return m.group(1) if m else None


def functional_of(path: Path) -> str | None:
    """PSlibrary functional name (pz, pbe, pbesol, blyp, pw91) from the UPF header, None if not recognised."""
    txt = path.read_text(errors="replace")[:20000]
    m = (re.search(r'functional\s*=\s*"([^"]+)"', txt)
         or re.search(r"^\s*(.+?)\s+Exchange-Correlation functional", txt, re.M))
    if not m:
        return None
    w = m.group(1).upper().split()
    if w in (["PBE"], ["PZ"], ["LDA"], ["PBESOL"], ["BLYP"], ["PW91"]):
        return {"LDA": "pz"}.get(w[0], w[0].lower())
    if "PSX" in w:
        return "pbesol"
    if "PBX" in w or "PBE" in w:
        return "pbe"
    if "LYP" in w or "BLYP" in w:
        return "blyp"
    if "GGX" in w:
        return "pw91"
    if "SLA" in w and ("PZ" in w or "NOGX" in w):
        return "pz"
    return None


def suggested_cutoffs(path: Path) -> tuple[float | None, float | None]:
    """'Suggested minimum cutoff for wavefunctions / charge density' from a PSlibrary PP_INFO, in Ry."""
    txt = path.read_text(errors="replace")[:20000]
    wf = re.search(r"Suggested minimum cutoff for wavefunctions:\s*([\d.]+)", txt)
    rho = re.search(r"Suggested minimum cutoff for charge density:\s*([\d.]+)", txt)
    return (float(wf.group(1)) if wf else None, float(rho.group(1)) if rho else None)


def paw_alternative(path: Path, accept=lambda p: True, func: str | None = None) -> Path | None:
    """The PSlibrary PAW file with the same element as `path` and functional `func` (default: that of `path`)
    for which accept(file) is true, from QE Studio's library or downloaded: 1.0.0 before older versions,
    valence tags in PSL_TAGS order."""
    el, func = element_of(path), func or functional_of(path)
    if not el or not func:
        return None
    for v in PSL_VERSIONS:
        for t in PSL_TAGS:
            n = f"{el}.{func}-{t + '-' if t else ''}kjpaw_psl.{v}.UPF"
            p = find(n)
            if p is None:
                online = exists_online(n)
                if online is None:          # offline: only the local library can be used
                    continue
                if not online:
                    continue
                try:
                    p = download(n)
                except (RuntimeError, FileNotFoundError, OSError):
                    continue
            if accept(p):
                return p
    return None


def download(name: str) -> Path:
    name = safe_name(name)
    LIBRARY.mkdir(parents=True, exist_ok=True)
    dest = LIBRARY / name
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(QE_URL.format(name=name), headers={"User-Agent": "qe-studio"})
    try:
        with urllib.request.urlopen(req, timeout=60) as r, open(tmp, "wb") as f:
            shutil.copyfileobj(r, f)
    except urllib.error.HTTPError as e:
        tmp.unlink(missing_ok=True)
        if e.code == 404:
            raise FileNotFoundError(f"{name} is not in the QE pseudopotential library "
                                    f"(pseudopotentials.quantum-espresso.org).") from None
        raise RuntimeError(f"{name}: download from the QE library failed (HTTP {e.code}).") from None
    ok, why = is_valid_upf(tmp)
    if not ok:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"{name}: download from the QE library failed ({why}). Upload the file yourself.")
    tmp.replace(dest)
    return dest


def ensure(names: list[str], dest_dir: Path, extra: list[Path] | None = None,
           allow_download: bool = True, log=print) -> dict:
    """Copy each pseudo into dest_dir. Returns {name: {"source":..., "z_valence":..., "replaced_by": ...}}.
    A name the QE library does not have (e.g. a valence tag that does not exist for that element) is replaced by
    the nearest existing PSlibrary file of the same element, functional and type; "replaced_by" then names it and
    the caller must use that file name in ATOMIC_SPECIES."""
    dest_dir.mkdir(parents=True, exist_ok=True)
    info = {}
    for name in dict.fromkeys(names):
        name = safe_name(name)
        target = dest_dir / name
        used = name
        if target.is_file() and is_valid_upf(target)[0]:
            src = "uploaded"
        else:
            p = find(name, extra)
            if p is None:
                if not allow_download:
                    raise RuntimeError(f"Pseudopotential {name} not found. Upload it or enable automatic download.")
                log(f"Downloading {name} from pseudopotentials.quantum-espresso.org ...")
                try:
                    p = download(name)
                    src = "downloaded from the QE library"
                except FileNotFoundError as e:
                    alt = find_replacement(name)
                    if not alt:
                        raise RuntimeError(f"{e} No similar file was found either; check the name or upload the "
                                           f"file with the input.") from None
                    p = find(alt) or download(alt)
                    used = alt
                    src = f"replacement for {name}, which the QE library does not have"
                    log(f"{e} Using the nearest existing file instead: {alt}.")
            else:
                src = str(p)
            target = dest_dir / used
            shutil.copy2(p, target)
        # keep a copy in the library so later runs need no download/upload
        LIBRARY.mkdir(parents=True, exist_ok=True)
        if not (LIBRARY / used).exists():
            shutil.copy2(target, LIBRARY / used)
        info[name] = {"source": src, "z_valence": z_valence(target)}
        if used != name:
            info[name]["replaced_by"] = used
    return info


def library_listing() -> list[str]:
    if not LIBRARY.is_dir():
        return []
    return sorted(p.name for p in LIBRARY.iterdir() if p.is_file() and not p.name.endswith(".part"))
