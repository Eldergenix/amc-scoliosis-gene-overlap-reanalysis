"""M10 chromatin-domain logic (pure functions, no I/O): domains disrupted by a breakpoint, the retained
part of each disrupted domain, and the genes in it. Coordinates are 1-based inclusive; a domain is
disrupted when start < breakpoint < end."""
from __future__ import annotations

import pandas as pd

GAP_CAP = 1_000_000        # exploratory gap neighbours: at most this far from the breakpoint (deviation D3)
SEG_COLS = ["cell", "side", "context", "kind", "bound_left", "bound_right", "ret_start", "ret_end"]


def containing(domains: pd.DataFrame, chrom: str, pos: int) -> pd.DataFrame:
    """Domains (chrom, start, end) with start < pos < end, smallest first."""
    x = domains[(domains["chrom"] == chrom) & (domains["start"] < pos) & (domains["end"] > pos)].copy()
    x["size"] = x["end"] - x["start"]
    return x.sort_values(["size", "start"]).reset_index(drop=True)


def gap_flanks(domains: pd.DataFrame, chrom: str, pos: int) -> tuple[int | None, int | None]:
    """Nearest domain end at or left of pos, and nearest domain start at or right of pos."""
    d = domains[domains["chrom"] == chrom]
    left = d.loc[d["end"] <= pos, "end"]
    right = d.loc[d["start"] >= pos, "start"]
    return (int(left.max()) if len(left) else None, int(right.min()) if len(right) else None)


def retained_segments(domains_by_cell: dict[str, pd.DataFrame], chrom: str, bp_left: int, bp_right: int,
                      gap_cap: int = GAP_CAP) -> pd.DataFrame:
    """One row per cell type, breakpoint side and context.

    context 'domain': kind 'largest' and 'smallest' domain containing the breakpoint; the retained segment is
    domain start .. bp-1 (left breakpoint) or bp+1 .. domain end (right breakpoint).
    context 'gap' (breakpoint in no domain): the segment between the breakpoint and the nearest domain
    boundary on the undeleted side, truncated at ``gap_cap`` bp (exploratory)."""
    rows = []
    for cell in sorted(domains_by_cell):
        d = domains_by_cell[cell]
        for side, pos in (("left", bp_left), ("right", bp_right)):
            x = containing(d, chrom, pos)
            if len(x):
                for kind, r in (("largest", x.iloc[-1]), ("smallest", x.iloc[0])):
                    seg = (int(r["start"]), pos - 1) if side == "left" else (pos + 1, int(r["end"]))
                    rows.append((cell, side, "domain", kind, int(r["start"]), int(r["end"]), *seg))
                continue
            gl, gr = gap_flanks(d, chrom, pos)
            edge = gl if side == "left" else gr
            if edge is None:
                continue
            seg = (max(edge, pos - gap_cap), pos - 1) if side == "left" else (pos + 1, min(edge, pos + gap_cap))
            if seg[0] <= seg[1]:
                rows.append((cell, side, "gap", "gap", gl, gr, *seg))
    return pd.DataFrame(rows, columns=SEG_COLS)


def breakpoint_table(domains_by_cell: dict[str, pd.DataFrame], chrom: str, bp_left: int, bp_right: int) -> pd.DataFrame:
    """Per cell type and side: number of domains containing the breakpoint, the largest and smallest of
    them, the flanking boundaries when the breakpoint is in a gap, and whether both breakpoints share
    their largest domain (then no domain boundary is removed)."""
    rows = []
    for cell in sorted(domains_by_cell):
        d = domains_by_cell[cell]
        big = {}
        for side, pos in (("left", bp_left), ("right", bp_right)):
            x = containing(d, chrom, pos)
            gl, gr = gap_flanks(d, chrom, pos)
            big[side] = (int(x.iloc[-1]["start"]), int(x.iloc[-1]["end"])) if len(x) else None
            rows.append({"cell": cell, "side": side, "breakpoint_grch37": pos, "n_domains_containing": len(x),
                         "largest_domain": f"{big[side][0]}-{big[side][1]}" if len(x) else "",
                         "smallest_domain": f"{int(x.iloc[0]['start'])}-{int(x.iloc[0]['end'])}" if len(x) else "",
                         "context": "domain" if len(x) else "gap",
                         "gap_left_boundary": gl if not len(x) else None, "gap_right_boundary": gr if not len(x) else None})
        same = big["left"] is not None and big["left"] == big["right"]
        for r in rows[-2:]:
            r["both_breakpoints_in_same_largest_domain"] = same
    return pd.DataFrame(rows)


def flag_deleted(genes: pd.DataFrame, del_start: int, del_end: int) -> pd.Series:
    """True for genes (start, end) that overlap the deleted interval by at least one base."""
    return (genes["start"] <= del_end) & (genes["end"] >= del_start)
