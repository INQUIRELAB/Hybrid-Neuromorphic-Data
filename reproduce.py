"""Reproduce all corpus counts, reporting-gap rates, screen sensitivities,
inter-rater agreement statistics, and analytical figures (Figs. 2 and 10)
from the four frozen CSV tables in this archive.

License: MIT
Requirements: Python 3.10+ (standard library only for verification;
matplotlib>=3.7 optional for regenerating vector Figs. 2 and 10).

Usage:
    python reproduce.py
    python reproduce.py --out-dir outputs --figures
"""
import argparse
import csv
import json
import pathlib
from collections import Counter
from decimal import Decimal, ROUND_HALF_UP

ROOT = pathlib.Path(__file__).resolve().parent

FAMILIES = [
    "RRAM/memristor",
    "PCM",
    "FeFET/FTJ",
    "Spintronic/dynamics",
    "Photonic",
    "2D/in-sensor",
    "Cross-cutting",
]

FIELDS_8 = [
    ("Nd", "technology_node"),
    ("Ac", "task_outcome"),
    ("Bl", "baseline"),
    ("Ev", "energy_power"),
    ("Eb", "energy_boundary"),
    ("La", "latency_throughput"),
    ("En", "endurance"),
    ("Rt", "retention"),
]

RAW_OPENALEX_HITS = 13812
POST_VENUE_HITS = 1432
POST_DOCTYPE_HITS = 1420

def load_csv(name: str) -> list:
    with (ROOT / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))

def is_reported(val: str) -> int:
    s = (val or "").strip()
    if not s:
        return 0
    sl = s.lower()
    if sl == "nr" or any(sl.startswith("nr" + ch) for ch in (" ", "(", ";", ".", ",", ":", "/", "-")):
        return 0
    if sl.startswith("not reported"):
        return 0
    return 1

def pct1(num: int, den: int) -> float:
    if not den:
        return 0.0
    val = (Decimal(num) * Decimal(100)) / Decimal(den)
    return float(val.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))

def cohens_kappa(y1: list, y2: list, order: list = None) -> dict:
    assert len(y1) == len(y2) and len(y1) > 0
    n = len(y1)
    cats = list(order) if order else sorted(set(y1) | set(y2))
    idx = {c: i for i, c in enumerate(cats)}
    k = len(cats)
    mat = [[0] * k for _ in range(k)]
    for a, b in zip(y1, y2):
        assert a in idx and b in idx, f"Unexpected category ({a!r}, {b!r})"
        mat[idx[a]][idx[b]] += 1
    agree = sum(mat[i][i] for i in range(k))
    po = agree / n
    pi_dot = [sum(mat[i][j] for j in range(k)) / n for i in range(k)]
    p_dotj = [sum(mat[i][j] for i in range(k)) / n for j in range(k)]
    pe = sum(pi_dot[i] * p_dotj[i] for i in range(k))
    kappa = None if abs(1.0 - pe) < 1e-12 else round((po - pe) / (1.0 - pe), 4)
    return {
        "agree": agree,
        "n": n,
        "percent_agreement": round(100.0 * po, 2),
        "kappa": kappa,
    }

def compute_all() -> dict:
    ledger = load_csv("master_ledger.csv")
    adj = load_csv("adjudication_screen.csv")
    search = load_csv("search_and_screening.csv")
    irr = load_csv("inter_rater_sample.csv")

    assert len(ledger) == 313, f"Expected 313 ledger rows, got {len(ledger)}"
    papers_all = {r["paper_id"] for r in ledger}
    assert len(papers_all) == 217, f"Expected 217 unique papers, got {len(papers_all)}"
    assert all(r["doi"].strip() and r["year"].strip() for r in ledger)

    flags_by_row = []
    for r in ledger:
        fl = {code: is_reported(r[col]) for code, col in FIELDS_8}
        if fl["Ev"] == 0:
            assert fl["Eb"] == 0, f"Eb=1 with Ev=0 on row {r['row_id']}"
        if r["evidence_tier"] == "T5":
            assert all(v == 0 for v in fl.values()), f"Non-NR field on T5 row {r['row_id']}"
        flags_by_row.append(fl)

    tiers_all = Counter(r["evidence_tier"] for r in ledger)
    assert dict(tiers_all) == {"T1": 46, "T2": 118, "T3": 43, "T4": 71, "T5": 35}

    in_scope_pairs = [
        (r, fl) for r, fl in zip(ledger, flags_by_row)
        if r["evidence_tier"] != "T5" and int(r["pure_cmos_comparator"]) == 0
    ]
    in_scope = [r for r, _ in in_scope_pairs]
    in_scope_papers = {r["paper_id"] for r in in_scope}
    cmos_rows = [r for r in ledger if int(r["pure_cmos_comparator"]) == 1]
    t5_papers = {r["paper_id"] for r in ledger if r["evidence_tier"] == "T5"}
    cmos_only_papers = papers_all - in_scope_papers - t5_papers
    assert len(in_scope) == 266 and len(in_scope_papers) == 176
    assert len(cmos_rows) == 12 and len(t5_papers) == 35 and len(cmos_only_papers) == 6

    tiers_in = Counter(r["evidence_tier"] for r in in_scope)
    assert dict(tiers_in) == {"T1": 38, "T2": 117, "T3": 43, "T4": 68}
    fab_in = tiers_in["T1"] + tiers_in["T2"] + tiers_in["T3"]
    assert fab_in == 198

    modality_counts = Counter(r["measurement_status"] for r in in_scope)
    paper_counts = Counter(r["paper_id"] for r in ledger)
    single_row_papers = sum(1 for c in paper_counts.values() if c == 1)
    multi_row_papers = sum(1 for c in paper_counts.values() if c > 1)
    assert single_row_papers == 151 and multi_row_papers == 66

    table7 = []
    table_c1 = []
    for fm in FAMILIES:
        sub = [(r, fl) for r, fl in in_scope_pairs if r["device_family"] == fm]
        tc = Counter(r["evidence_tier"] for r, _ in sub)
        n_f = len(sub)
        table7.append({
            "family": fm,
            "T1": tc["T1"],
            "T2": tc["T2"],
            "T3": tc["T3"],
            "T4": tc["T4"],
            "total": n_f,
            "fabricated": tc["T1"] + tc["T2"] + tc["T3"],
        })
        ac_c = sum(fl["Ac"] for _, fl in sub)
        ev_c = sum(fl["Ev"] for _, fl in sub)
        eb_c = sum(fl["Eb"] for _, fl in sub)
        both_c = sum(1 for _, fl in sub if fl["Ac"] == 1 and fl["Ev"] == 1)
        table_c1.append({
            "family": fm,
            "n": n_f,
            "ac": ac_c,
            "ac_pct": pct1(ac_c, n_f),
            "ev": ev_c,
            "ev_pct": pct1(ev_c, n_f),
            "eb": eb_c,
            "eb_pct": pct1(eb_c, n_f),
            "both": both_c,
            "both_pct": pct1(both_c, n_f),
        })

    gaps = {}
    for code, _ in FIELDS_8:
        nr_rows = sum(1 for _, fl in in_scope_pairs if fl[code] == 0)
        by_pid = {}
        for r, fl in in_scope_pairs:
            by_pid.setdefault(r["paper_id"], []).append(fl[code])
        nr_papers = sum(1 for vals in by_pid.values() if all(v == 0 for v in vals))
        by_fam = []
        for fm in FAMILIES:
            sub = [(r, fl) for r, fl in in_scope_pairs if r["device_family"] == fm]
            fnr = sum(1 for _, fl in sub if fl[code] == 0)
            by_fam.append({"family": fm, "nr": fnr, "n": len(sub), "pct": pct1(fnr, len(sub))})
        by_fam.sort(key=lambda x: (-x["pct"], -x["nr"], x["family"]))
        gaps[code] = {
            "nr_rows": nr_rows,
            "row_rate_pct": pct1(nr_rows, len(in_scope)),
            "nr_papers": nr_papers,
            "paper_rate_pct": pct1(nr_papers, len(in_scope_papers)),
            "top3_families": by_fam[:3],
        }

    screen_rows = [r for r, fl in in_scope_pairs if r["evidence_tier"] in ("T1", "T2") and fl["Ac"] == 1]
    screen_pids = {r["paper_id"] for r in screen_rows}
    assert len(screen_rows) == 115 and len(screen_pids) == 108
    assert len(adj) == 108 and {r["paper_id"] for r in adj} == screen_pids

    outside_pids = in_scope_papers - screen_pids
    in_by_pid = {}
    for r in in_scope:
        in_by_pid.setdefault(r["paper_id"], []).append(r)
    ns_no_task = 0
    ns_single_dev = 0
    ns_sim_only = 0
    for pid in outside_pids:
        tiers = {r["evidence_tier"] for r in in_by_pid[pid]}
        if tiers & {"T1", "T2"}:
            ns_no_task += 1
        elif "T3" in tiers:
            ns_single_dev += 1
        else:
            ns_sim_only += 1
    assert ns_no_task == 31 and ns_single_dev == 24 and ns_sim_only == 13

    tally = Counter(r["outcome"] for r in adj)
    assert dict(tally) == {"P1": 56, "P2": 44, "P3": 5, "PASS": 3}

    stream_by_pid = {}
    for r in ledger:
        stream_by_pid.setdefault(r["paper_id"], r["retrieval_stream"])
    stream_counts = Counter(stream_by_pid.values())
    assert stream_counts["Stream A"] == 95
    assert stream_counts["Stream A+B"] == 47
    assert stream_counts["Stream B"] == 75

    strict_pass = sum(1 for r in adj if r["outcome"] == "PASS" and r["paper_id"] != "b11")
    frame_adj = [r for r in adj if stream_by_pid[r["paper_id"]] in ("Stream A", "Stream A+B")]
    end_task_adj = [r for r in adj if r["task_category"] != "Primitive VMM/readout"]
    class_adj = [r for r in adj if r["task_category"] == "Classification/recognition"]
    sensitivities = {
        "base": [tally["PASS"], len(adj)],
        "strict_metered_only": [strict_pass, len(adj)],
        "stream_a_frame_only": [sum(1 for r in frame_adj if r["outcome"] == "PASS"), len(frame_adj)],
        "end_task_only": [sum(1 for r in end_task_adj if r["outcome"] == "PASS"), len(end_task_adj)],
        "classification_only": [sum(1 for r in class_adj if r["outcome"] == "PASS"), len(class_adj)],
    }
    assert sensitivities == {
        "base": [3, 108],
        "strict_metered_only": [2, 108],
        "stream_a_frame_only": [2, 94],
        "end_task_only": [3, 100],
        "classification_only": [3, 87],
    }

    assert len(search) == 1416
    missing_abs = sum(1 for r in search if int(r["has_abstract"]) == 0)
    in_corpus_frame = sum(1 for r in search if r["screening_status"] == "In corpus")
    excluded_ta = sum(1 for r in search if r["screening_status"] == "Excluded at title/abstract")
    cand_checked = sum(1 for r in search if r["screening_status"] == "Candidate checked (non-qualifying)")
    cand_unob = sum(1 for r in search if r["screening_status"] == "Candidate unobtainable")
    venues_matched = len({r["venue"].strip() for r in search})
    assert (
        missing_abs == 128
        and in_corpus_frame == 142
        and excluded_ta == 1084
        and cand_checked == 153
        and cand_unob == 37
        and venues_matched == 34
    )

    assert len(irr) == 35
    t1 = [r["rater1_tier"] for r in irr]
    t2 = [r["rater2_tier"] for r in irr]
    edge = [r for r in irr if r["stratum"] == "Edge case"]
    s1 = [r["rater1_screen"] for r in irr]
    s2 = [r["rater2_screen"] for r in irr]
    elig_pairs = [(a, b) for a, b in zip(s1, s2) if a != "NA" and b != "NA"]
    irr_metrics = {
        "screen_qualification": cohens_kappa(
            ["PASS" if v == "PASS" else "NON_PASS" for v in s1],
            ["PASS" if v == "PASS" else "NON_PASS" for v in s2],
            ["PASS", "NON_PASS"],
        ),
        "pure_cmos": cohens_kappa(
            [r["rater1_pure_cmos"] for r in irr],
            [r["rater2_pure_cmos"] for r in irr],
            ["0", "1"],
        ),
        "tier_edge_cases": cohens_kappa(
            [r["rater1_tier"] for r in edge],
            [r["rater2_tier"] for r in edge],
            ["T1", "T2", "T3", "T4", "T5"],
        ),
        "field_En": cohens_kappa([r["rater1_En"] for r in irr], [r["rater2_En"] for r in irr], ["0", "1"]),
        "field_Ac": cohens_kappa([r["rater1_Ac"] for r in irr], [r["rater2_Ac"] for r in irr], ["0", "1"]),
        "field_Ev": cohens_kappa([r["rater1_Ev"] for r in irr], [r["rater2_Ev"] for r in irr], ["0", "1"]),
        "field_Eb": cohens_kappa([r["rater1_Eb"] for r in irr], [r["rater2_Eb"] for r in irr], ["0", "1"]),
        "screen_eligibility": cohens_kappa(
            ["ELIG" if v != "NA" else "NA" for v in s1],
            ["ELIG" if v != "NA" else "NA" for v in s2],
            ["ELIG", "NA"],
        ),
        "tier_all35": cohens_kappa(t1, t2, ["T1", "T2", "T3", "T4", "T5"]),
        "screen_verdict_mutually_eligible": cohens_kappa(
            [a for a, _ in elig_pairs],
            [b for _, b in elig_pairs],
            ["PASS", "P1", "P2", "P3"],
        ),
    }

    return {
        "ledger": {
            "total_rows": len(ledger),
            "unique_papers": len(papers_all),
            "single_row_papers": single_row_papers,
            "multi_row_papers": multi_row_papers,
            "tiers_all": dict(sorted(tiers_all.items())),
            "excluded_t5_reviews": len(t5_papers),
            "excluded_pure_cmos_only_papers": len(cmos_only_papers),
            "pure_cmos_rows": len(cmos_rows),
            "in_scope_rows": len(in_scope),
            "in_scope_papers": len(in_scope_papers),
            "in_scope_tiers": dict(sorted(tiers_in.items())),
            "in_scope_fabricated": fab_in,
            "in_scope_simulated": tiers_in["T4"],
            "modality_counts": dict(sorted(modality_counts.items())),
            "outside_screen_papers": {
                "total": len(outside_pids),
                "array_or_chip_no_task": ns_no_task,
                "single_device_only": ns_single_dev,
                "simulation_only": ns_sim_only,
            },
        },
        "screen": {
            "screen_rows": len(screen_rows),
            "screen_papers": len(adj),
            "outcomes": dict(sorted(tally.items())),
            "sensitivities": sensitivities,
        },
        "search": {
            "raw_openalex_hits": RAW_OPENALEX_HITS,
            "post_venue_hits": POST_VENUE_HITS,
            "post_doctype_hits": POST_DOCTYPE_HITS,
            "deduped_frame": len(search),
            "target_journals": venues_matched,
            "missing_abstracts": missing_abs,
            "excluded_title_abstract": excluded_ta,
            "candidates_checked": cand_checked,
            "candidates_unobtainable": cand_unob,
            "in_corpus_frame": in_corpus_frame,
            "stream_counts": dict(stream_counts),
        },
        "reporting_gaps": gaps,
        "table7_substrate_tier": table7,
        "table_c1_criterion_availability": table_c1,
        "inter_rater": irr_metrics,
    }

def make_figures(summary: dict, out_dir: pathlib.Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, FancyBboxPatch, PathPatch
    from matplotlib.path import Path as MplPath

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.linewidth": 0.6,
        "mathtext.default": "regular",
    })

    INK = "#111827"
    BODY = "#374151"
    SLATE = "#475569"
    SLATE_D = "#334155"
    MUTED = "#6B7280"
    RIBBON = "#64748B"
    DROP = "#94A3B8"
    RULE = "#CBD5E1"
    ACCENT = "#1D4E7A"
    ACC_BG = "#EDF3F8"
    TINT_1 = "#F8FAFC"
    TINT_2 = "#F1F5F9"

    def draw_ribbon(ax, x0, y0_t, y0_b, x1, y1_t, y1_b, fc, alpha=0.35, ec="none", lw=0.0, zorder=2):
        dx = x1 - x0
        cx0, cx1 = x0 + 0.48 * dx, x0 + 0.52 * dx
        verts = [
            (x0, y0_t), (cx0, y0_t), (cx1, y1_t), (x1, y1_t),
            (x1, y1_b), (cx1, y1_b), (cx0, y0_b), (x0, y0_b), (x0, y0_t),
        ]
        codes = [
            MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
            MplPath.LINETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4, MplPath.CLOSEPOLY,
        ]
        ax.add_patch(PathPatch(MplPath(verts, codes), facecolor=fc, alpha=alpha, edgecolor=ec, lw=lw, zorder=zorder))

    def add_rrect(ax, x, y, w, h, fc, ec, lw=0.9, rad=3.5, zorder=3):
        ax.add_patch(FancyBboxPatch(
            (x, y), w, h, boxstyle=f"round,pad=0,rounding_size={rad}",
            facecolor=fc, edgecolor=ec, lw=lw, zorder=zorder,
        ))

    out_dir.mkdir(parents=True, exist_ok=True)
    L = summary["ledger"]
    S = summary["screen"]
    Q = summary["search"]

    n_tot = L["unique_papers"]
    n_in_oa = Q["in_corpus_frame"]
    n_stream = Q["stream_counts"]["Stream B"]
    n_rev = L["excluded_t5_reviews"]
    n_cmos = L["excluded_pure_cmos_only_papers"]
    n_excl = n_rev + n_cmos
    n_scope = L["in_scope_papers"]
    ns = L["outside_screen_papers"]
    n_ns_tot = ns["total"]
    n_ns_arr = ns["array_or_chip_no_task"]
    n_ns_dev = ns["single_device_only"]
    n_ns_sim = ns["simulation_only"]
    n_scr = S["screen_papers"]
    n_p1 = S["outcomes"]["P1"]
    n_p2 = S["outcomes"]["P2"]
    n_p3 = S["outcomes"]["P3"]
    n_fail = n_p1 + n_p2 + n_p3
    n_qual = S["outcomes"]["PASS"]

    W, H = 516.0, 200.0
    fig = plt.figure(figsize=(W / 72.0, H / 72.0), dpi=300, facecolor="#ffffff")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    ax.axis("off")

    ax.text(10, 14, "Literature screening and joint-measured qualification", fontsize=8.6, fontweight="bold", color=INK, va="baseline")
    ax.text(10, 24.5, f"OpenAlex 34-venue frame ({n_in_oa} papers) + citation chaining ({n_stream} papers)", fontsize=6.9, color=MUTED, va="baseline")
    ax.plot([10, 506], [30.0, 30.0], color=RULE, lw=0.7)

    y0 = 55.0
    h_max = 92.0
    h1 = h_max
    h2 = h_max * (n_scope / n_tot)
    h3 = h_max * (n_scr / n_tot)
    h4 = 4.2
    x1, x2, x3, x4 = 14.0, 142.0, 270.0, 384.0
    bw = 9.5

    draw_ribbon(ax, x1 + bw, y0, y0 + h2, x2, y0, y0 + h2, RIBBON, 0.22)
    draw_ribbon(ax, x2 + bw, y0, y0 + h3, x3, y0, y0 + h3, RIBBON, 0.28)
    draw_ribbon(ax, x3 + bw, y0, y0 + h4, x4, y0, y0 + h4, ACCENT, 0.88)

    draw_ribbon(ax, x1 + bw, y0 + h2, y0 + h1, x1 + bw + 72, 145.0, 159.0, DROP, 0.24)
    draw_ribbon(ax, x2 + bw, y0 + h3, y0 + h2, x2 + bw + 76, 126.0, 152.0, DROP, 0.22)
    draw_ribbon(ax, x3 + bw, y0 + h4, y0 + h3, x3 + bw + 66, 100.0, 138.0, DROP, 0.26)

    add_rrect(ax, x1, y0, bw, h1, SLATE, "none", lw=0, rad=1.5, zorder=4)
    add_rrect(ax, x2, y0, bw, h2, SLATE, "none", lw=0, rad=1.5, zorder=4)
    add_rrect(ax, x3, y0, bw, h3, SLATE_D, "none", lw=0, rad=1.5, zorder=4)
    add_rrect(ax, x4, y0, bw, h4, ACCENT, "none", lw=0, rad=1.2, zorder=4)

    ax.text(x1, 43.5, f"{n_tot} papers", fontsize=8.1, fontweight="bold", color=INK)
    ax.text(x1, 51.5, "Full corpus", fontsize=6.8, color=MUTED)
    ax.text(x2, 43.5, f"{n_scope} in-scope", fontsize=8.1, fontweight="bold", color=INK)
    ax.text(x2, 51.5, "Emerging devices", fontsize=6.8, color=MUTED)
    ax.text(x3, 43.5, f"{n_scr} screened", fontsize=8.1, fontweight="bold", color=INK)
    ax.text(x3, 51.5, "Hardware + task score", fontsize=6.8, color=MUTED)
    ax.text(x4, 43.5, f"{n_qual} qualify ({pct1(n_qual, n_scr):.1f}%)", fontsize=8.4, fontweight="bold", color=ACCENT)
    ax.text(x4, 51.5, "Accuracy + energy", fontsize=6.8, color=ACCENT)

    ax.plot([x4 + bw + 3, x4 + bw + 11], [y0 + h4 / 2, y0 + h4 / 2], color=ACCENT, lw=1.0, zorder=5)
    qx = x4 + bw + 14
    ax.text(qx, 61.5, r"WO$_x$/CMOS (306.7 mW)", fontsize=7.1, fontweight="bold", color=ACCENT)
    ax.text(qx, 72.0, "DPU (159.4 W)", fontsize=7.1, fontweight="bold", color=ACCENT)
    ax.text(qx, 82.5, "ACCEL (4.38 nJ/frame)", fontsize=7.1, fontweight="bold", color=ACCENT)

    ax.text(x1, 173, f"\u2212{n_excl} excluded", fontsize=7.3, fontweight="bold", color=SLATE)
    ax.text(x1, 183.5, f"{n_rev} reviews \u00B7 {n_cmos} pure-CMOS", fontsize=6.8, color=MUTED)

    ax.text(x2, 165, f"\u2212{n_ns_tot} outside screen", fontsize=7.3, fontweight="bold", color=SLATE)
    ax.text(x2, 175.5, f"{n_ns_arr} no task score \u00B7 {n_ns_dev} single-device", fontsize=6.8, color=MUTED)
    ax.text(x2, 186.0, f"{n_ns_sim} simulation-only", fontsize=6.8, color=MUTED)

    fx = 352.0
    ax.text(fx, 112, f"\u2212{n_fail} fail screen", fontsize=7.5, fontweight="bold", color=INK)
    ax.text(fx, 124, f"{n_p1} ({pct1(n_p1, n_scr):.1f}%) no hardware accuracy", fontsize=6.9, color=BODY)
    ax.text(fx, 135, f"{n_p2} ({pct1(n_p2, n_scr):.1f}%) no measured energy", fontsize=6.9, color=BODY)
    ax.text(fx, 146, f"{n_p3} ({pct1(n_p3, n_scr):.1f}%) partial boundary", fontsize=6.9, color=BODY)

    fig.savefig(out_dir / "fig_02_flow_reconciliation.pdf", bbox_inches=None)
    fig.savefig(out_dir / "fig_02_flow_reconciliation.png", dpi=300, bbox_inches=None)
    plt.close(fig)

    W, H = 516.0, 260.0
    fig = plt.figure(figsize=(W / 72.0, H / 72.0), dpi=300, facecolor="#ffffff")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    ax.axis("off")

    ax.text(10, 15, "Nested energy-accounting boundaries (L0\u2013L4)", fontsize=8.5, fontweight="bold", color=INK)
    ax.text(294, 15, "Corpus anchors & screen outcome", fontsize=8.5, fontweight="bold", color=INK)
    ax.plot([10, 274], [21, 21], color=RULE, lw=0.7)
    ax.plot([294, 508], [21, 21], color=RULE, lw=0.7)

    levels = [
        (10, 28, 264, 212, "#ffffff", ACCENT, 1.15, "L4 \u00B7 Full system / wall plug", "Laser, thermal control, off-chip memory, host/I/O", ACCENT, BODY),
        (20, 62, 244, 168, ACC_BG, ACCENT, 0.90, "L3 \u00B7 Integrated chip / SoC", "On-chip controller, SRAM, activations, leakage", ACCENT, BODY),
        (30, 98, 224, 122, "#ffffff", DROP, 0.80, "L2 \u00B7 Macro + on-chip periphery", "Drivers, TIAs, ADCs/DACs, write\u2013verify", INK, MUTED),
        (40, 134, 204, 76, TINT_1, DROP, 0.80, "L1 \u00B7 Core array / optical mesh", "IR drop, sneak paths, phase-shifter holding", INK, MUTED),
        (50, 170, 184, 30, TINT_2, INK, 0.85, "L0 \u00B7 Single device / cell", "Single pulse energy (aJ\u2013pJ/op)", INK, MUTED),
    ]
    for x, y, w, h, fc, ec, lw, ttl, sub, tcol, scol in levels:
        add_rrect(ax, x, y, w, h, fc, ec, lw=lw, rad=3.0, zorder=2)
        ax.text(x + 8, y + 13.5, ttl, fontsize=7.6, fontweight="bold", color=tcol, zorder=3)
        ax.text(x + 8, y + 24.5, sub, fontsize=6.8, color=scol, zorder=3)

    anchors = [
        (45, 274, 44, True, "L4 \u00B7 QUALIFIES", "DPU (Zhou 2021): 159.4 W (all optics + host)", "ACCEL (Y. Chen 2023): 4.38 nJ/frame (chip + laser)"),
        (79, 264, 86, True, "L3 \u00B7 QUALIFIES", r"WO$_x$/CMOS (Cai 2019): 306.7 mW whole chip", "235.3 mW digital + 64.4 mW analog + 7 mW crossbar"),
        (115, 254, 128, False, "L2 \u00B7 PARTIAL BOUNDARY", "5-chip PCM: 20.0 (L2) \u2192 6.94 TOPS/W (est. full system)", "HERMES (excl. host) \u00B7 MRAM+TDC 347 \u03BCW (excl. host)"),
        (151, 244, 170, False, "L1 \u00B7 ARRAY ONLY", "PCM grid (Eryilmaz 2014): 4.8 & 52.8 nJ (array only)", "MZI mesh (Shen 2017): ~10 mW/shifter (no converters)"),
        (185, 234, 212, False, "L0 \u00B7 DEVICE ONLY", "FTJ (Ma 2020): 500 aJ/bit (50-nm projection)", "Fe-diode RC (Z. Chen 2023): 11.8 \u03BCW/input (device)"),
    ]
    xm = 283.0
    for idx, (y_left, x_left, y_right, is_qual, hdr, line1, line2) in enumerate(anchors):
        ccol = ACCENT if is_qual else DROP
        clw = 1.0 if is_qual else 0.75
        ax.plot([x_left, xm, xm, 291.5], [y_left, y_left, y_right, y_right], color=ccol, lw=clw, zorder=4)
        ax.add_patch(Circle((292.0, y_right), radius=2.0, facecolor=ccol, edgecolor="none", zorder=5))
        ax.text(298, y_right + 2.5, hdr, fontsize=7.4, fontweight="bold", color=ACCENT if is_qual else SLATE)
        ax.text(298, y_right + 13.3, line1, fontsize=7.0, color=INK if is_qual else BODY)
        ax.text(298, y_right + 24.3, line2, fontsize=6.8, color=MUTED)
        if idx < len(anchors) - 1:
            ax.plot([298, 508], [y_right + 30.8, y_right + 30.8], color=RULE, lw=0.5)

    ax.text(10, 253, "Rule: compare energy metrics only within the same boundary level; never extrapolate L0\u2013L2 to L3\u2013L4.", fontsize=6.7, color=MUTED)
    fig.savefig(out_dir / "fig_10_energy_boundaries.pdf", bbox_inches=None)
    fig.savefig(out_dir / "fig_10_energy_boundaries.png", dpi=300, bbox_inches=None)
    plt.close(fig)

def main():
    ap = argparse.ArgumentParser(description="Verify all counts, gap rates, screen outcomes, IRR metrics, and figures.")
    ap.add_argument("--out-dir", type=pathlib.Path, default=None, help="Optional directory for JSON summary and figures.")
    ap.add_argument("--figures", action="store_true", help="Regenerate vector Figs. 2 and 10 (requires matplotlib>=3.7).")
    args = ap.parse_args()

    summary = compute_all()
    L = summary["ledger"]
    S = summary["screen"]
    Q = summary["search"]
    G = summary["reporting_gaps"]
    I = summary["inter_rater"]

    print("REPRODUCE PASS")
    print(f"  Ledger    : {L['total_rows']} rows / {L['unique_papers']} papers (T1={L['tiers_all']['T1']}, T2={L['tiers_all']['T2']}, T3={L['tiers_all']['T3']}, T4={L['tiers_all']['T4']}, T5={L['tiers_all']['T5']})")
    print(f"  In-scope  : {L['in_scope_rows']} rows / {L['in_scope_papers']} papers ({L['in_scope_fabricated']} fabricated, {L['in_scope_simulated']} simulated)")
    print(f"  Screen    : {S['screen_rows']} rows / {S['screen_papers']} papers | PASS={S['outcomes']['PASS']} (2 strict), P1={S['outcomes']['P1']}, P2={S['outcomes']['P2']}, P3={S['outcomes']['P3']}")
    print(f"  Gaps (%)  : En={G['En']['row_rate_pct']}, Rt={G['Rt']['row_rate_pct']}, Nd={G['Nd']['row_rate_pct']} (papers={G['Nd']['paper_rate_pct']}), Eb={G['Eb']['row_rate_pct']}, Ev={G['Ev']['row_rate_pct']}, La={G['La']['row_rate_pct']}, Ac={G['Ac']['row_rate_pct']}, Bl={G['Bl']['row_rate_pct']}")
    print(f"  Search    : {Q['deduped_frame']} frame rows ({Q['target_journals']} journals, {Q['in_corpus_frame']} in corpus, {Q['excluded_title_abstract']} excluded T/A, {Q['candidates_checked']} checked, {Q['candidates_unobtainable']} unobtainable)")
    print(f"  IRR (n=35): qual={I['screen_qualification']['agree']}/35 (k={I['screen_qualification']['kappa']}), cmos={I['pure_cmos']['agree']}/35, edge={I['tier_edge_cases']['agree']}/10, elig={I['screen_eligibility']['agree']}/35 (k={I['screen_eligibility']['kappa']}), tier={I['tier_all35']['agree']}/35 (k={I['tier_all35']['kappa']}), verdict={I['screen_verdict_mutually_eligible']['agree']}/{I['screen_verdict_mutually_eligible']['n']} (k={I['screen_verdict_mutually_eligible']['kappa']})")

    if args.out_dir is not None:
        args.out_dir.mkdir(parents=True, exist_ok=True)
        (args.out_dir / "summary_metrics.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n")
        print(f"  JSON saved: {args.out_dir / 'summary_metrics.json'}")
    if args.figures:
        fig_dir = args.out_dir if args.out_dir is not None else (ROOT / "figures")
        make_figures(summary, fig_dir)
        print(f"  Figs saved: {fig_dir / 'fig_02_flow_reconciliation.pdf'}, {fig_dir / 'fig_10_energy_boundaries.pdf'}")

if __name__ == "__main__":
    main()
