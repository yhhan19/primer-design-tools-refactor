"""Independently audit exported witnesses and plot a completed landscape run."""
import csv
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

base = Path(sys.argv[1])
label = sys.argv[2] if len(sys.argv) > 2 else "BTV segment 1"

def rows(path):
    with Path(path).open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))

fig, axes = plt.subplots(2, 1, figsize=(9, 7))
for pool in (1, 2):
    prefix = str(base) + f".pool{pool}"
    meta = {row["key"]: row["value"] for row in rows(prefix + ".kpartite.meta.tsv")}
    k, stride = int(meta["partitions"]), int(meta["node_id_stride"])
    samples = rows(prefix + ".landscape.tsv")
    optimized = "raw_affected_primers" in samples[0]
    assert len(samples) >= 2
    witnesses = {}
    for row in rows(prefix + ".landscape.primers.tsv"):
        cutoff = float(row["cutoff_cal_per_mol"])
        panel = witnesses.setdefault(cutoff, {})
        p, candidate = int(row["partition"]), int(row["candidate_index"])
        assert p not in panel
        panel[p] = candidate
    allowed = {}
    for row in rows(prefix + ".kpartite.allowed_pairs.tsv"):
        target = int(row["pool_target_index"])
        allowed.setdefault(target, set()).add((int(row["left_node_id"]) % stride,
                                              int(row["right_node_id"]) % stride))
    edges = {}
    panels = {tuple(panel[p] for p in range(k)) for panel in witnesses.values()}
    needed_edges = {(p * stride + panel[p], q * stride + panel[q])
                    for panel in panels for p in range(k) for q in range(p + 1, k)}
    with open(prefix + ".kpartite.edges.tsv") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            source, target = int(row["source"]), int(row["target"])
            if (source, target) in needed_edges:
                edges[source, target] = float(row["weight_cal_per_mol"])
    profiles = []
    for panel in panels:
        minima = [math.inf] * k
        for p in range(k):
            for q in range(p + 1, k):
                dg = edges[p * stride + panel[p], q * stride + panel[q]]
                minima[p] = min(minima[p], dg)
                minima[q] = min(minima[q], dg)
        profiles.append(minima)
    x, primer_percent, amp_percent, severity_kcal = [], [], [], []
    for row in samples:
        cutoff = float(row["cutoff_cal_per_mol"])
        panel = witnesses[cutoff]
        assert set(panel) == set(range(k))
        for amp in range(k // 2):
            assert (panel[2 * amp], panel[2 * amp + 1]) in allowed[amp]
        affected, severity, bad = set(), 0.0, 0
        for p in range(k):
            for q in range(p + 1, k):
                dg = edges[p * stride + panel[p], q * stride + panel[q]]
                if dg < cutoff:
                    affected.update((p, q))
                    severity += cutoff - dg
                    bad += 1
        amps = len({p // 2 for p in affected})
        assert len(affected) == int(row["affected_primers"])
        if optimized:
            assert int(row["raw_affected_primers"]) >= len(affected)
            assert int(row["restarts"]) > 0 and int(row["iterations"]) > 0
        assert len(affected) == min(sum(dg < cutoff for dg in profile) for profile in profiles)
        assert amps == int(row["affected_amplicons"])
        assert bad == int(row["bad_pairs"])
        assert math.isclose(severity, float(row["severity_cal_per_mol"]), abs_tol=1e-7)
        x.append(cutoff / 1000)
        primer_percent.append(100 * len(affected) / k)
        amp_percent.append(100 * amps / (k / 2))
        severity_kcal.append(severity / 1000)
    assert primer_percent == sorted(primer_percent)
    counts = [round(p * k / 100) for p in primer_percent]
    ax = axes[pool - 1]
    color = "#1676b8" if pool == 1 else "#df7b21"
    if optimized:
        own_counts = [int(row["raw_affected_primers"]) for row in samples]
        ax.plot(x, own_counts, "--", color=color, alpha=.4, linewidth=1)
        ax.scatter(x, own_counts, color=color, s=30, zorder=3)
    else:
        ax.step(x, counts, where="post", color=color, linewidth=1.7)
        ax.scatter(x, counts, color=color, s=15, zorder=3)
    ax.set_title(f"Pool {pool}: {k} primers")
    ax.set_ylabel("Affected primers (count)")
    ax.set_yticks(range(0, k + 1, max(1, k // 14)))
    ax.grid(alpha=.2)
    ax.set_ylim(-.3, k + .3)
    ax.set_xlabel("Dimer cutoff (kcal/mol)")
    print(f"PASS: pool {pool}: {len(samples)} witnesses, allowed pairs and all metrics independently verified")
fig.suptitle(label + " — affected-primer-only landscape\n" +
             ("Independent search at every dot; dashed lines are visual guides; heuristic results"
              if optimized else "Exact transition locations over observed panels; no optimality guarantee"),
             fontsize=13)
fig.tight_layout(rect=(0, 0, 1, .92))
fig.savefig(str(base) + ".landscape-comparison.png", dpi=170)
fig.savefig(str(base) + ".landscape-comparison.svg")
