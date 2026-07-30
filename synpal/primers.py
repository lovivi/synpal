"""Gibson primer design heuristics for SynPAL (stdlib only).

This module upgrades the design pipeline's fixed 20 bp bind / 40 bp overlap
stubs to a documented, Tm-aware heuristic suitable as a *starting point* for
assembly planning — not a foundry-ready oligo design service.

Tm method: Wallace rule (``primer_method = "wallace_heuristic_v1"``)
====================================================================
For short oligos (roughly 14–25 nt binding regions)::

    Tm (°C) ≈ 2·(A+T) + 4·(G+C)

This is the classic "2+4" rule. It is **intentionally simple** and has well-
known limits:

* Valid only for short primers in standard PCR buffer approximations; it
  ignores salt, DMSO, mismatches, and secondary structure.
* Overestimates Tm for long oligos; full-primer Tm (overlap arm + binding)
  reported here is therefore only an approximate upper-bound style number.
* No nearest-neighbour ΔH/ΔS table, no hairpin/dimer/misprime screening.
* Poly-A/T runs and extreme GC are *flagged* as warnings, not redesigned away.

Prefer Wallace here for auditability under the project's stdlib-only constraint.
If a foundry needs industrial oligos, re-design with a nearest-neighbour tool
(e.g. Primer3) using these sequences as seeds.

Overlap GC guidance
===================
Gibson overlaps ideally sit near 0.35–0.65 GC. The pipeline prefers a 40 bp
overlap when that range is met, else scans 40–60 bp for the best GC fit.

Binding region
==============
``pick_binding`` slides the binding length from ``min_len`` to ``max_len`` at
the fragment end used by that primer (forward = 5' of the cassette; reverse =
3' of the cassette) and chooses the shortest length whose Wallace Tm falls in
``target_tm``. If none hit, it returns the length with Tm closest to the
target midpoint and appends a warning.
"""
from __future__ import annotations

from typing import Optional, Sequence, Tuple

__all__ = [
    "PRIMER_METHOD",
    "PRIMER_LIMITATION",
    "simple_tm",
    "gc_fraction",
    "pick_binding",
    "pick_overlap_len",
    "build_fragment_primers",
    "validate_overlap_chain",
    "primer_warnings_for_seq",
]

# Method tag written into construct / design reports.
PRIMER_METHOD = "wallace_heuristic_v1"

PRIMER_LIMITATION = (
    "Wallace Tm = 2*(A+T)+4*(G+C) for short binding regions only; full-primer "
    "Tm is approximate; no salt/NN model, no hairpin/dimer/misprime checks; "
    "terminal GC-clamp tails are placeholder vector homology, not a real "
    "backbone arm. Re-design with Primer3 (or equivalent) before ordering."
)

# Defaults matching the pipeline task brief.
DEFAULT_TARGET_TM: Tuple[float, float] = (58.0, 62.0)
DEFAULT_BIND_RANGE: Tuple[int, int] = (18, 25)
DEFAULT_OVERLAP_RANGE: Tuple[int, int] = (40, 60)
PREFERRED_OVERLAP = 40
GC_IDEAL: Tuple[float, float] = (0.35, 0.65)
POLY_RUN = 6  # warn on A/T (or G/C) homopolymers of this length or more

_COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def rev_comp(seq: str) -> str:
    """Reverse complement; non-ACGT letters are left unchanged after reverse."""
    return seq.translate(_COMPLEMENT)[::-1]


def _clean(seq: str) -> str:
    return (seq or "").strip().upper().replace(" ", "").replace("\n", "")


def simple_tm(seq: str) -> float:
    """Wallace rule Tm (°C): ``2*(A+T) + 4*(G+C)``.

    Non-ACGT bases (e.g. ``N``) are ignored in the count (they contribute 0).
    Empty sequence → 0.0. Documented limits: see module docstring.
    """
    s = _clean(seq)
    if not s:
        return 0.0
    a = s.count("A")
    t = s.count("T")
    g = s.count("G")
    c = s.count("C")
    return float(2 * (a + t) + 4 * (g + c))


def gc_fraction(seq: str) -> Optional[float]:
    """GC fraction over ACGT bases only; ``None`` if no ACGT bases."""
    s = _clean(seq)
    acgt = [b for b in s if b in "ACGT"]
    if not acgt:
        return None
    return (acgt.count("G") + acgt.count("C")) / len(acgt)


def primer_warnings_for_seq(seq: str, *, label: str = "seq") -> list:
    """Hard / soft checks on a primer or overlap string.

    * Hard (always emitted if true): contains ``N``.
    * Soft: poly-A/T run length >= 6; GC outside 0.35–0.65 (when measurable).
    """
    warnings: list = []
    s = _clean(seq)
    if not s:
        return warnings
    if "N" in s:
        warnings.append(f"{label}: contains N (ambiguous base)")
    # poly-A / poly-T (also flag poly-G/C as assembly risk)
    for base, name in (("A", "poly-A"), ("T", "poly-T"),
                       ("G", "poly-G"), ("C", "poly-C")):
        if base * POLY_RUN in s:
            warnings.append(f"{label}: {name} run length>={POLY_RUN}")
    gcf = gc_fraction(s)
    if gcf is not None and not (GC_IDEAL[0] <= gcf <= GC_IDEAL[1]):
        warnings.append(
            f"{label}: GC={gcf:.2f} outside ideal {GC_IDEAL[0]:.2f}-{GC_IDEAL[1]:.2f}"
        )
    return warnings


def pick_binding(
    seq: str,
    target_tm: Tuple[float, float] = DEFAULT_TARGET_TM,
    min_len: int = DEFAULT_BIND_RANGE[0],
    max_len: int = DEFAULT_BIND_RANGE[1],
    end: str = "5p",
) -> dict:
    """Choose a binding oligo at one end of ``seq`` with Wallace Tm in range.

    Parameters
    ----------
    seq:
        Cassette / fragment body (transcriptional orientation).
    target_tm:
        Inclusive ``(lo, hi)`` °C window for the *binding* region only.
    min_len, max_len:
        Binding length bounds (inclusive).
    end:
        ``"5p"`` → take from the 5' end (forward primer bind);
        ``"3p"`` → take from the 3' end (reverse primer bind template).

    Returns
    -------
    dict with ``seq``, ``bind_len``, ``tm``, ``end``, ``in_range``, ``warnings``.
    """
    s = _clean(seq)
    if end not in ("5p", "3p"):
        raise ValueError(f"end must be '5p' or '3p', got {end!r}")
    if min_len < 1 or max_len < min_len:
        raise ValueError(f"invalid bind length range {min_len}-{max_len}")
    if len(s) < min_len:
        # Best effort: use the whole sequence.
        bind = s
        tm = simple_tm(bind)
        lo, hi = target_tm
        warn = [f"sequence shorter than min_len={min_len}; used full length {len(s)}"]
        if not (lo <= tm <= hi):
            warn.append(
                f"Tm={tm:.1f} outside target {lo}-{hi}; best-effort on short seq"
            )
        warn.extend(primer_warnings_for_seq(bind, label="bind"))
        return {
            "seq": bind,
            "bind_len": len(bind),
            "tm": tm,
            "end": end,
            "in_range": lo <= tm <= hi,
            "warnings": warn,
        }

    lo_tm, hi_tm = target_tm
    mid = (lo_tm + hi_tm) / 2.0
    max_len = min(max_len, len(s))

    best = None  # (priority_tuple, candidate_dict)
    # Prefer shortest in-range; among out-of-range, closest Tm to midpoint,
    # then shorter.
    for length in range(min_len, max_len + 1):
        bind = s[:length] if end == "5p" else s[-length:]
        tm = simple_tm(bind)
        in_range = lo_tm <= tm <= hi_tm
        # sort key: in_range first (True>False via negation), then |tm-mid|, then len
        key = (0 if in_range else 1, abs(tm - mid), length)
        cand = {
            "seq": bind,
            "bind_len": length,
            "tm": tm,
            "end": end,
            "in_range": in_range,
            "warnings": [],
        }
        if best is None or key < best[0]:
            best = (key, cand)

    assert best is not None
    result = best[1]
    if not result["in_range"]:
        result["warnings"].append(
            f"no bind length in {min_len}-{max_len} hit Tm "
            f"{lo_tm}-{hi_tm}; best-effort Tm={result['tm']:.1f} "
            f"len={result['bind_len']}"
        )
    result["warnings"].extend(
        primer_warnings_for_seq(result["seq"], label="bind")
    )
    return result


def pick_overlap_len(
    seq_for_overlap: str,
    min_len: int = DEFAULT_OVERLAP_RANGE[0],
    max_len: int = DEFAULT_OVERLAP_RANGE[1],
    prefer: int = PREFERRED_OVERLAP,
) -> dict:
    """Choose an overlap length in ``[min_len, max_len]`` with good GC.

    Prefers ``prefer`` (default 40) when its GC is in 0.35–0.65; otherwise
    scans the range for the length whose GC is closest to 0.5 (ties → shorter,
    then closer to ``prefer``).
    """
    s = _clean(seq_for_overlap)
    if len(s) < min_len:
        ov = s
        gcf = gc_fraction(ov)
        warn = [f"overlap source shorter than {min_len} bp; used {len(s)} bp"]
        if gcf is not None and not (GC_IDEAL[0] <= gcf <= GC_IDEAL[1]):
            warn.append(f"overlap GC={gcf:.2f} outside ideal range")
        return {
            "length": len(ov),
            "seq": ov,
            "gc": gcf,
            "warnings": warn,
        }

    max_len = min(max_len, len(s))
    prefer = max(min_len, min(prefer, max_len))

    def score(length: int) -> tuple:
        ov = s[-length:]  # Gibson 5' arm is the upstream cassette terminus
        gcf = gc_fraction(ov)
        if gcf is None:
            gcf = 0.5
        in_ideal = GC_IDEAL[0] <= gcf <= GC_IDEAL[1]
        # prefer ideal GC, then prefer==length, then |gc-0.5|, then shorter
        return (
            0 if in_ideal else 1,
            0 if length == prefer else 1,
            abs(gcf - 0.5),
            length,
            abs(length - prefer),
        )

    # Always evaluate preferred first for the documented default path.
    lengths = list(range(min_len, max_len + 1))
    best_len = min(lengths, key=score)
    ov = s[-best_len:]
    gcf = gc_fraction(ov)
    warnings: list = []
    if gcf is not None and not (GC_IDEAL[0] <= gcf <= GC_IDEAL[1]):
        warnings.append(
            f"overlap GC={gcf:.2f} outside ideal {GC_IDEAL[0]:.2f}-{GC_IDEAL[1]:.2f} "
            f"at best-effort length {best_len}"
        )
    warnings.extend(primer_warnings_for_seq(ov, label="overlap"))
    # de-dup while preserving order
    seen = set()
    uniq = []
    for w in warnings:
        if w not in seen:
            seen.add(w)
            uniq.append(w)
    return {
        "length": best_len,
        "seq": ov,
        "gc": gcf,
        "warnings": uniq,
    }


def build_fragment_primers(
    fragment_seq: str,
    overlap_5p: str = "",
    overlap_3p: str = "",
    bind_len_range: Tuple[int, int] = DEFAULT_BIND_RANGE,
    target_tm: Tuple[float, float] = DEFAULT_TARGET_TM,
) -> dict:
    """Build forward/reverse Gibson primers for one cassette body.

    Parameters
    ----------
    fragment_seq:
        Cassette sequence in transcriptional orientation (not including the
        5' PCR overhang already — that is supplied as ``overlap_5p``).
    overlap_5p:
        Sequence prepended to the forward primer (upstream terminus or a
        placeholder clamp for the first fragment).
    overlap_3p:
        Sequence prepended to the reverse primer (typically a placeholder
        clamp for the last fragment; empty for intermediate fragments under
        the intrinsic-3'-junction scheme).
    bind_len_range:
        ``(min, max)`` binding length.
    target_tm:
        Wallace Tm window for the binding region only.

    Returns
    -------
    dict::

        {
          "fwd": <full forward primer>,
          "rev": <full reverse primer>,
          "bind_fwd": <binding only>,
          "bind_rev_template": <binding template on + strand>,
          "bind_len_fwd", "bind_len_rev",
          "tm_bind_fwd", "tm_bind_rev",
          "tm_full_fwd", "tm_full_rev",   # Wallace on full oligo (approx)
          "overlap_5p", "overlap_3p",
          "overlap_5p_len", "overlap_3p_len",
          "warnings": [...],
          "primer_method": PRIMER_METHOD,
        }
    """
    body = _clean(fragment_seq)
    ov5 = _clean(overlap_5p)
    ov3 = _clean(overlap_3p)
    min_len, max_len = bind_len_range

    fwd_bind = pick_binding(body, target_tm=target_tm,
                            min_len=min_len, max_len=max_len, end="5p")
    rev_bind = pick_binding(body, target_tm=target_tm,
                            min_len=min_len, max_len=max_len, end="3p")

    fwd = ov5 + fwd_bind["seq"]
    # Reverse primer: 5' tail (ov3, already primer-oriented) + RC of 3' bind.
    rev = ov3 + rev_comp(rev_bind["seq"])

    warnings: list = []
    warnings.extend(f"fwd_{w}" if not w.startswith("fwd") else w
                    for w in fwd_bind["warnings"])
    # Tag reverse bind warnings clearly.
    for w in rev_bind["warnings"]:
        warnings.append(w if w.startswith("rev") else f"rev_{w}")

    for label, piece in (("overlap_5p", ov5), ("overlap_3p", ov3),
                         ("fwd_full", fwd), ("rev_full", rev)):
        for w in primer_warnings_for_seq(piece, label=label):
            if w not in warnings:
                warnings.append(w)

    # Hard check: no N in final primers (also already warned).
    if "N" in fwd or "N" in rev:
        # Keep as warning; caller may choose to reject.
        if "primer contains N" not in warnings:
            warnings.append("primer contains N")

    return {
        "fwd": fwd,
        "rev": rev,
        "bind_fwd": fwd_bind["seq"],
        "bind_rev_template": rev_bind["seq"],
        "bind_len_fwd": fwd_bind["bind_len"],
        "bind_len_rev": rev_bind["bind_len"],
        "tm_bind_fwd": fwd_bind["tm"],
        "tm_bind_rev": rev_bind["tm"],
        "tm_full_fwd": simple_tm(fwd),
        "tm_full_rev": simple_tm(rev),
        "overlap_5p": ov5,
        "overlap_3p": ov3,
        "overlap_5p_len": len(ov5),
        "overlap_3p_len": len(ov3),
        "warnings": warnings,
        "primer_method": PRIMER_METHOD,
    }


def validate_overlap_chain(
    fragments: Sequence[dict],
    full_construct_seq: Optional[str] = None,
    overlap_attr: str = "five_overlap",
) -> dict:
    """Reconstruct the full construct by chaining Gibson fragment sequences.

    Each fragment dict must provide:

    * ``seq`` — PCR product (``five_overlap + cassette`` for j>0; cassette for j=0)
    * optionally ``five_overlap`` / ``five_overlap_len`` for stricter checks

    Reconstruction: start with fragment 0's ``seq``; for each subsequent
    fragment, append ``seq[overlap_len:]`` where ``overlap_len`` is the length
    of its 5' overlap (from ``five_overlap`` or ``five_overlap_len``).

    If ``full_construct_seq`` is given, the reconstructed sequence is compared
    to it (case-insensitive).

    Returns ``{"ok", "reconstructed", "expected", "message", "overlap_checks"}``.
    """
    if not fragments:
        ok = full_construct_seq in (None, "")
        return {
            "ok": ok,
            "reconstructed": "",
            "expected": full_construct_seq or "",
            "message": "no fragments" if ok else "no fragments but expected sequence",
            "overlap_checks": [],
        }

    overlap_checks: list = []
    reconstructed = _clean(fragments[0]["seq"])
    for j in range(1, len(fragments)):
        frag = fragments[j]
        seq = _clean(frag["seq"])
        ov = _clean(frag.get(overlap_attr) or frag.get("five_overlap") or "")
        if not ov and frag.get("five_overlap_len"):
            n = int(frag["five_overlap_len"])
            ov = seq[:n]
        if not ov:
            return {
                "ok": False,
                "reconstructed": reconstructed,
                "expected": _clean(full_construct_seq or ""),
                "message": f"fragment {j + 1} missing 5' overlap",
                "overlap_checks": overlap_checks,
            }
        # The 5' overlap must equal the previous reconstructed terminus.
        prev_tail = reconstructed[-len(ov):]
        match = prev_tail == ov
        overlap_checks.append({
            "fragment_index": j + 1,
            "overlap_len": len(ov),
            "matches_previous_terminus": match,
        })
        if not match:
            return {
                "ok": False,
                "reconstructed": reconstructed,
                "expected": _clean(full_construct_seq or ""),
                "message": (
                    f"fragment {j + 1} five_overlap does not match previous "
                    f"terminus (len={len(ov)})"
                ),
                "overlap_checks": overlap_checks,
            }
        if not seq.startswith(ov):
            return {
                "ok": False,
                "reconstructed": reconstructed,
                "expected": _clean(full_construct_seq or ""),
                "message": f"fragment {j + 1} seq does not start with five_overlap",
                "overlap_checks": overlap_checks,
            }
        reconstructed += seq[len(ov):]

    expected = _clean(full_construct_seq) if full_construct_seq is not None else None
    if expected is not None:
        ok = reconstructed == expected
        msg = "reconstructed sequence matches full_construct_seq" if ok else (
            f"length reconstructed={len(reconstructed)} expected={len(expected)}; "
            "sequence mismatch"
        )
    else:
        ok = True
        msg = "chain consistent (no expected sequence provided)"

    return {
        "ok": ok,
        "reconstructed": reconstructed,
        "expected": expected if expected is not None else "",
        "message": msg,
        "overlap_checks": overlap_checks,
    }
