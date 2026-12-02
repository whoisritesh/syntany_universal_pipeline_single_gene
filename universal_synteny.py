#!/usr/bin/env python3
"""
Universal Zero-to-End Multi-Species & Multi-Strain Synteny Pipeline
Supports: Viruses, Bacteria, Archaea, Fungi, Plants, Animals (2 to 200+ genomes)
Outputs: Macro Karyotype, Single-Gene Micro-Synteny, Circular Circos Plot, Summary CSV & Explained HTML Report
"""

import os
import re
import sys
import csv
import gzip
import json
import shutil
import base64
import argparse
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.backends.backend_pdf import PdfPages
from Bio import SeqIO
from pycirclize import Circos

ORGANELLE_RE = re.compile(r"(^chrM$|^chrC$|^MT$|^Pltd$|mitochondri|chloroplast|plastid)", re.IGNORECASE)

def run_cmd(cmd, cwd=None, check=True):
    res = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True)
    if check and res.returncode != 0:
        raise RuntimeError(f"Command failed: {' '.join(cmd)}\nSTDERR: {res.stderr}")
    return res

def open_any(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")

def parse_attrs(attr_str):
    out = {}
    for item in attr_str.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
    return out

def sanitize(text):
    return re.sub(r"[^A-Za-z0-9._-]", "_", text)

def img_b64(path):
    if not os.path.exists(path):
        return ""
    with open(path, "rb") as f:
        return base64.b64encode(f.read()).decode("utf-8")

# -------------------------------------------------------------------------
# STAGE 1: UNIVERSAL DATA FETCHER
# -------------------------------------------------------------------------
def fetch_genome(sample, raw_dir):
    sid = sample["sample_id"]
    src = sample["source"]
    out_gff = os.path.join(raw_dir, f"{sid}.gff3")
    out_faa = os.path.join(raw_dir, f"{sid}.faa")

    if os.path.exists(out_gff) and os.path.exists(out_faa) and os.path.getsize(out_gff) > 0:
        return sid, out_gff, out_faa

    if src.lower() == "local":
        g_in, f_in = sample["gff_path"], sample["faa_path"]
        if not (os.path.exists(g_in) and os.path.exists(f_in)):
            raise FileNotFoundError(f"[{sid}] Local files not found: {g_in}, {f_in}")
        with open_any(g_in) as src_f, open(out_gff, "w") as dst_f:
            shutil.copyfileobj(src_f, dst_f)
        with open_any(f_in) as src_f, open(out_faa, "w") as dst_f:
            shutil.copyfileobj(src_f, dst_f)
        return sid, out_gff, out_faa

    zip_path = os.path.join(raw_dir, f"{sid}_ncbi.zip")
    tmp_dir = os.path.join(raw_dir, f"tmp_{sid}")
    os.makedirs(tmp_dir, exist_ok=True)

    if src.startswith(("GCF_", "GCA_")):
        cmd = ["datasets", "download", "genome", "accession", src, "--include", "gff3,protein", "--filename", zip_path]
    else:
        cmd = ["datasets", "download", "genome", "taxon", src, "--reference", "--assembly-source", "RefSeq",
               "--include", "gff3,protein", "--filename", zip_path]

    import time
    for attempt in range(3):
        try:
            run_cmd(cmd)
            break
        except RuntimeError:
            if attempt == 2:
                cmd_fb = ["datasets", "download", "genome", "taxon", src, "--assembly-level", "complete,chromosome",
                          "--include", "gff3,protein", "--filename", zip_path]
                run_cmd(cmd_fb)
            else:
                time.sleep(2 * (attempt + 1))

    run_cmd(["unzip", "-q", "-o", zip_path, "-d", tmp_dir])

    gff_found, faa_found = None, None
    for root, _, files in os.walk(tmp_dir):
        for fn in files:
            if fn.endswith(".gff") or fn.endswith(".gff3"):
                gff_found = os.path.join(root, fn)
            elif fn == "protein.faa":
                faa_found = os.path.join(root, fn)

    if not gff_found or not faa_found:
        raise RuntimeError(f"[{sid}] Missing genomic.gff or protein.faa in NCBI package for '{src}'")

    shutil.move(gff_found, out_gff)
    shutil.move(faa_found, out_faa)
    shutil.rmtree(tmp_dir, ignore_errors=True)
    if os.path.exists(zip_path):
        os.remove(zip_path)
    return sid, out_gff, out_faa

# -------------------------------------------------------------------------
# STAGE 2: KINGDOM-ADAPTIVE ISOFORM DEDUPLICATION & BED/PEP STANDARDIZATION
# -------------------------------------------------------------------------
def prepare_jcvi_inputs(sid, gff_path, faa_path, work_dir, max_scaffolds=20, focal_query="", family_kw=""):
    proteins = {rec.id: str(rec.seq).rstrip("*") for rec in SeqIO.parse(faa_path, "fasta")}
    if not proteins:
        raise ValueError(f"[{sid}] Empty protein FASTA: {faa_path}")

    chrom_lengths = {}
    organelles = set()
    gene_coords = {}
    gene_aliases = {}
    gene_products = {}
    mrna_to_gene = {}
    gene_prots = defaultdict(set)

    with open_any(gff_path) as fh:
        for line in fh:
            if line.startswith("##sequence-region"):
                p = line.strip().split()
                if len(p) >= 4:
                    chrom_lengths[p[1]] = int(p[3])
                continue
            if line.startswith("#") or not line.strip():
                continue
            cols = line.strip().split("\t")
            if len(cols) < 9:
                continue

            chrom, _, ftype, start, end, _, strand, _, attr_str = cols
            start, end = int(start), int(end)
            attrs = parse_attrs(attr_str)
            if end > chrom_lengths.get(chrom, 0):
                chrom_lengths[chrom] = end

            if ORGANELLE_RE.search(chrom) or (ftype == "region" and ORGANELLE_RE.search(attrs.get("genome", ""))):
                organelles.add(chrom)
                continue

            if ftype in ("gene", "pseudogene"):
                gid = attrs.get("ID")
                if gid:
                    gene_coords[gid] = (chrom, start, end, strand)
                    aliases = {gid, attrs.get("Name", ""), attrs.get("gene", ""), attrs.get("locus_tag", "")}
                    gene_aliases[gid] = {a for a in aliases if a}

            elif ftype in ("mRNA", "transcript", "primary_transcript"):
                tid = attrs.get("ID")
                parent = attrs.get("Parent", "").split(",")[0]
                if tid and parent:
                    mrna_to_gene[tid] = parent
                    if attrs.get("product"):
                        gene_products[parent] = attrs.get("product")

            elif ftype == "CDS":
                pid = attrs.get("protein_id") or attrs.get("Name")
                parent_tid = attrs.get("Parent", "").split(",")[0]
                gid = mrna_to_gene.get(parent_tid, parent_tid)
                if gid not in gene_coords and pid in proteins:
                    pseudo_gid = attrs.get("locus_tag") or attrs.get("ID") or pid
                    if pseudo_gid not in gene_coords:
                        gene_coords[pseudo_gid] = (chrom, start, end, strand)
                        gene_aliases[pseudo_gid] = {pseudo_gid, pid, attrs.get("gene", "")}
                    gid = pseudo_gid

                if gid in gene_coords and pid in proteins:
                    gene_prots[gid].add(pid)
                    if attrs.get("product") and gid not in gene_products:
                        gene_products[gid] = attrs.get("product")

    non_org = {c: l for c, l in chrom_lengths.items() if c not in organelles}
    if not non_org:
        non_org = chrom_lengths
    total_bp = sum(non_org.values())
    # Keep major chromosomes/scaffolds >= 2% of total genome size so micro-contigs don't overlap labels
    dynamic_min_len = max(1000, int(total_bp * 0.02))

    valid_chroms = sorted(
        [c for c, l in non_org.items() if l >= dynamic_min_len],
        key=lambda c: non_org[c],
        reverse=True
    )[:max_scaffolds]
    if not valid_chroms:
        valid_chroms = sorted(
            [c for c, l in non_org.items() if l >= 5000],
            key=lambda c: non_org[c],
            reverse=True
        )[:max_scaffolds]
    valid_set = set(valid_chroms)

    bed_rows, pep_rows = [], []
    focal_hit = None
    family_hits = {}
    kw_re = re.compile(re.escape(family_kw), re.IGNORECASE) if family_kw else None

    for gid, (chrom, start, end, strand) in gene_coords.items():
        if chrom not in valid_set or gid not in gene_prots:
            continue
        best_pid = max(gene_prots[gid], key=lambda p: (len(proteins[p]), p))
        seq = proteins[best_pid]
        if len(seq) < 10:
            continue

        clean_id = f"{sid}_{sanitize(gid)}"
        bed_rows.append((chrom, max(0, start - 1), end, clean_id, 0, strand))
        pep_rows.append((clean_id, seq))

        short_label = next((a for a in gene_aliases.get(gid, []) if not a.startswith("gene-")), gid.replace("gene-", ""))
        prod_desc = gene_products.get(gid, "")

        if focal_query and not focal_hit:
            if any(focal_query.lower() in a.lower() for a in gene_aliases.get(gid, set())):
                focal_hit = {
                    "species": sid,
                    "query": focal_query,
                    "clean_id": clean_id,
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "protein_id": best_pid,
                    "protein_len": len(seq),
                    "product": prod_desc
                }

        if kw_re and (kw_re.search(prod_desc) or any(kw_re.search(a) for a in gene_aliases.get(gid, []))):
            family_hits[clean_id] = short_label

    chrom_rank = {c: i for i, c in enumerate(valid_chroms)}
    bed_rows.sort(key=lambda r: (chrom_rank[r[0]], r[1], r[2]))

    with open(os.path.join(work_dir, f"{sid}.bed"), "w") as bfh:
        for r in bed_rows:
            bfh.write("\t".join(map(str, r)) + "\n")

    with open(os.path.join(work_dir, f"{sid}.pep"), "w") as pfh:
        for gid, seq in pep_rows:
            pfh.write(f">{gid}\n{seq}\n")

    used_chroms = [c for c in valid_chroms if any(r[0] == c for r in bed_rows)]
    return {
        "sample_id": sid,
        "chroms": used_chroms,
        "chrom_sizes": {c: non_org[c] for c in used_chroms},
        "gene_count": len(bed_rows),
        "total_bp": sum(non_org[c] for c in used_chroms),
        "focal_hit": focal_hit,
        "family_hits": family_hits
    }

# -------------------------------------------------------------------------
# STAGE 3: SCALABLE PAIRWISE ORTHOLOGY, COLLINEARITY & SYNTENIC DEPTH
# -------------------------------------------------------------------------
def run_pairwise_synteny(q_sp, s_sp, q_genes, s_genes, work_dir, threads, evalue, cscore):
    prefix = f"{q_sp}.{s_sp}"
    last_file = os.path.join(work_dir, f"{prefix}.last")
    anchors_file = os.path.join(work_dir, f"{prefix}.anchors")
    simple_file = os.path.join(work_dir, f"{prefix}.simple")

    min_genes = min(q_genes, s_genes)
    adaptive_min_size = max(3, min(30, min_genes // 500))

    if not os.path.exists(last_file):
        run_cmd([
            "diamond", "blastp",
            "--query", f"{q_sp}.pep",
            "--db", f"{s_sp}.dmnd",
            "--out", f"{prefix}.last",
            "--outfmt", "6",
            "--evalue", str(evalue),
            "--max-target-seqs", "5",
            "--threads", str(threads),
            "--sensitive", "--quiet"
        ], cwd=work_dir)

    run_cmd([
        sys.executable, "-m", "jcvi.compara.blastfilter", f"{prefix}.last",
        f"--sbed={s_sp}.bed", f"--qbed={q_sp}.bed", f"--cscore={cscore}"
    ], cwd=work_dir)

    run_cmd([
        sys.executable, "-m", "jcvi.compara.synteny", "scan",
        f"{prefix}.last.filtered", f"{prefix}.anchors",
        f"--qbed={q_sp}.bed", f"--sbed={s_sp}.bed", f"--min_size={adaptive_min_size}"
    ], cwd=work_dir)

    depth_str = "1:1"
    if os.path.exists(anchors_file) and os.path.getsize(anchors_file) > 0:
        run_cmd([
            sys.executable, "-m", "jcvi.compara.synteny", "simple",
            f"{prefix}.anchors", f"--qbed={q_sp}.bed", f"--sbed={s_sp}.bed"
        ], cwd=work_dir)
        d_res = run_cmd([
            sys.executable, "-m", "jcvi.compara.synteny", "depth", f"{prefix}.anchors"
        ], cwd=work_dir, check=False)
        m = re.search(r"(\d+:\d+\s+pattern)", d_res.stdout + d_res.stderr)
        if m:
            depth_str = m.group(1)

    return prefix, anchors_file, simple_file, adaptive_min_size, depth_str

# -------------------------------------------------------------------------
# STAGE 4: MULTI-SCALE FIGURES (KARYOTYPE + MICRO-SYNTENY + CIRCOS)
# -------------------------------------------------------------------------
def load_bed_records(sp, work_dir):
    genes, idx_map, chrom_map = [], {}, defaultdict(list)
    with open(os.path.join(work_dir, f"{sp}.bed")) as fh:
        for line in fh:
            c, s, e, gid, _, st = line.strip().split("\t")
            rec = {"chrom": c, "start": int(s), "end": int(e), "id": gid, "strand": st, "rank": len(chrom_map[c])}
            idx_map[gid] = len(genes)
            genes.append(rec)
            chrom_map[c].append(rec)
    return genes, idx_map, chrom_map

def parse_anchors(path):
    blocks, curr = [], []
    if not os.path.exists(path):
        return blocks
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith("###"):
                if curr:
                    blocks.append(curr)
                    curr = []
            else:
                p = line.split("\t")
                if len(p) >= 2:
                    curr.append((p[0], p[1]))
    if curr:
        blocks.append(curr)
    return blocks

def plot_multi_track_microsynteny(species_order, beds_data, pairs, focal_meta, results_dir, work_dir, window=10, max_tracks=12):
    anchor_sp = focal_meta["species"]
    f_id = focal_meta["clean_id"]
    a_genes, a_idx, a_chroms = beds_data[anchor_sp]
    if f_id not in a_idx:
        return None, [], {}

    f_rec = a_genes[a_idx[f_id]]
    c_list = a_chroms[f_rec["chrom"]]
    w0, w1 = max(0, f_rec["rank"] - window), min(len(c_list), f_rec["rank"] + window + 1)
    anchor_win = c_list[w0:w1]

    orth_map = defaultdict(lambda: defaultdict(list))
    for q_sp, s_sp in pairs:
        for blk in parse_anchors(os.path.join(work_dir, f"{q_sp}.{s_sp}.anchors")):
            for q, s in blk:
                orth_map[q_sp][q].append((s_sp, s))
                orth_map[s_sp][s].append((q_sp, q))

    tracks = [{
        "species": anchor_sp,
        "label": f"{anchor_sp}\n({f_rec['chrom']})",
        "genes": anchor_win,
        "focal": {f_id},
        "syn": {g["id"] for g in anchor_win if g["id"] in orth_map[anchor_sp]}
    }]

    for sp in species_order:
        if sp == anchor_sp or len(tracks) >= max_tracks:
            continue
        t_genes, t_idx, t_chroms = beds_data[sp]
        hits = []
        for g in anchor_win:
            for sp_h, g_h in orth_map[anchor_sp].get(g["id"], []):
                if sp_h == sp and g_h in t_idx:
                    hits.append((g["id"] == f_id, t_genes[t_idx[g_h]]))
        if not hits:
            continue
        hits.sort(key=lambda x: (not x[0], x[1]["chrom"], x[1]["rank"]))
        best_hit = hits[0][1]
        tc_list = t_chroms[best_hit["chrom"]]
        tw0, tw1 = max(0, best_hit["rank"] - window), min(len(tc_list), best_hit["rank"] + window + 1)
        t_win = tc_list[tw0:tw1]

        focal_orths = {g_h for sp_h, g_h in orth_map[anchor_sp].get(f_id, []) if sp_h == sp}
        syn_ids = {g_h for ag in anchor_win for sp_h, g_h in orth_map[anchor_sp].get(ag["id"], []) if sp_h == sp}
        tracks.append({
            "species": sp,
            "label": f"{sp}\n({best_hit['chrom']})",
            "genes": t_win,
            "focal": focal_orths,
            "syn": syn_ids
        })

    n_trk = len(tracks)
    fig, ax = plt.subplots(figsize=(13.5, max(4.5, 1.45 * n_trk)), dpi=300)
    pos_map = {}

    for t_i, trk in enumerate(tracks):
        y = n_trk - 1 - t_i
        g_list = trk["genes"]
        ax.plot([0.06, 0.96], [y, y], color="#64748b", lw=1.8, zorder=1)
        ax.text(0.05, y, trk["label"], ha="right", va="center", fontsize=9.5, fontweight="bold", color="#0f172a")

        step = 0.88 / max(1, len(g_list))
        aw, ah = step * 0.72, 0.22
        for i, g in enumerate(g_list):
            xc = 0.08 + (i + 0.5) * step
            gid = g["id"]
            pos_map[(t_i, gid)] = (xc, y)
            if gid in trk["focal"]:
                fc, ec, z = "#D90429", "#8D0801", 4
            elif gid in trk["syn"]:
                fc, ec, z = "#0077B6", "#03045E", 3
            else:
                fc, ec, z = "#CBD5E1", "#64748B", 2

            x0, x1, hd = xc - aw/2, xc + aw/2, aw * 0.30
            verts = ([(x0, y - ah/2), (x1 - hd, y - ah/2), (x1, y), (x1 - hd, y + ah/2), (x0, y + ah/2)]
                     if g["strand"] == "+" else
                     [(x1, y - ah/2), (x0 + hd, y - ah/2), (x0, y), (x0 + hd, y + ah/2), (x1, y + ah/2)])
            ax.add_patch(patches.Polygon(verts, closed=True, facecolor=fc, edgecolor=ec, lw=0.9, zorder=z))

            short_lbl = gid.split("_", 1)[-1].replace("gene-", "")
            if gid in trk["focal"]:
                lbl = focal_meta["query"] if (t_i == 0 and focal_meta["query"] in short_lbl) else short_lbl
                ax.text(xc, y + 0.15, lbl, ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#D90429")
            elif i % 3 == 0:
                ax.text(xc, y - 0.15, short_lbl, ha="center", va="top", fontsize=6.5, color="#334155", rotation=25)

    for t_i in range(n_trk - 1):
        sp_top, sp_bot = tracks[t_i]["species"], tracks[t_i + 1]["species"]
        for g_top in tracks[t_i]["genes"]:
            gid_t = g_top["id"]
            if (t_i, gid_t) not in pos_map:
                continue
            xt, yt = pos_map[(t_i, gid_t)]
            for sp_h, gid_b in orth_map[sp_top].get(gid_t, []):
                if sp_h == sp_bot and (t_i + 1, gid_b) in pos_map:
                    xb, yb = pos_map[(t_i + 1, gid_b)]
                    is_f = (gid_t in tracks[t_i]["focal"])
                    verts = [(xt - 0.006, yt - 0.11), (xt + 0.006, yt - 0.11),
                             (xb + 0.006, yb + 0.11), (xb - 0.006, yb + 0.11)]
                    ax.add_patch(patches.Polygon(verts, closed=True,
                                                 facecolor="#D90429" if is_f else "#38BDF8",
                                                 alpha=0.62 if is_f else 0.28, zorder=1))

    legend_items = [
        patches.Patch(facecolor="#D90429", edgecolor="#8D0801", label=f"Focal Target Gene ({focal_meta['query']}) & Orthologs"),
        patches.Patch(facecolor="#0077B6", edgecolor="#03045E", label="Conserved Collinear Neighbors"),
        patches.Patch(facecolor="#CBD5E1", edgecolor="#64748B", label="Lineage-Specific / Accessory Locus (PAV)"),
        patches.Patch(facecolor="#38BDF8", alpha=0.45, label="Syntenic Ortholog Link")
    ]
    ax.legend(handles=legend_items, loc="upper center", bbox_to_anchor=(0.5, 1.18), ncol=2, frameon=True, fontsize=8.5)
    ax.set_xlim(-0.07, 1.0)
    ax.set_ylim(-0.5, n_trk - 0.3)
    ax.axis("off")
    plt.tight_layout()
    png_out = os.path.join(results_dir, "microsynteny_focal_locus.png")
    pdf_out = os.path.join(results_dir, "microsynteny_focal_locus.pdf")
    plt.savefig(pdf_out, dpi=300, bbox_inches="tight")
    plt.savefig(png_out, dpi=300, bbox_inches="tight")
    plt.close()
    return png_out, anchor_win, dict(orth_map[anchor_sp])

def plot_circular_circos(meta_list, work_dir, results_dir, focal_meta, family_kw):
    """Generates collision-free Dual-Species Circular Gene-Family/Locus Synteny Plot."""
    if len(meta_list) < 2:
        return None, 0

    m_q, m_s = meta_list[0], meta_list[1]
    q_sp, s_sp = m_q["sample_id"], m_s["sample_id"]
    simple_f = os.path.join(work_dir, f"{q_sp}.{s_sp}.simple")
    anchors_f = os.path.join(work_dir, f"{q_sp}.{s_sp}.anchors")
    if not (os.path.exists(simple_f) and os.path.exists(anchors_f)):
        return None, 0

    q_bed = {r["id"]: r for r in load_bed_records(q_sp, work_dir)[0]}
    s_bed = {r["id"]: r for r in load_bed_records(s_sp, work_dir)[0]}

    sector_sizes, chrom_to_sec, sec_colors = {}, {}, {}
    for i, c in enumerate(m_q["chroms"], 1):
        sec = f"{q_sp}_C{i}"
        sector_sizes[sec] = m_q["chrom_sizes"][c]
        chrom_to_sec[c] = sec
        sec_colors[sec] = "#E63946"

    for i, c in enumerate(m_s["chroms"], 1):
        sec = f"{s_sp}_C{i}"
        sector_sizes[sec] = m_s["chrom_sizes"][c]
        chrom_to_sec[c] = sec
        sec_colors[sec] = "#2A9D8F"

    fam_q = dict(m_q.get("family_hits", {}))
    fam_q[focal_meta["clean_id"]] = focal_meta["query"]

    links, s_labels, priority_lbls = [], {}, {focal_meta["query"]}
    for q, s in [x for blk in parse_anchors(anchors_f) for x in blk]:
        if q in fam_q and q in q_bed and s in s_bed:
            links.append((q, s))
            sl = s.split("_", 1)[-1].replace("gene-", "")
            s_labels[s] = sl
            if q == focal_meta["clean_id"]:
                priority_lbls.add(sl)

    # If no keyword hits exist (or focal gene is PAV-absent), highlight evenly spaced anchor landmarks
    if not links:
        all_anc = [x for blk in parse_anchors(anchors_f) for x in blk]
        step = max(1, len(all_anc) // 40)
        for q, s in all_anc[::step]:
            if q in q_bed and s in s_bed:
                links.append((q, s))
                fam_q[q] = q.split("_", 1)[-1].replace("gene-", "")
                s_labels[s] = s.split("_", 1)[-1].replace("gene-", "")

    total_bp = sum(sector_sizes.values())
    usable_deg = 360.0 - len(sector_sizes) * 3.0
    circos = Circos(sector_sizes, space=3)

    q_raw, s_raw = defaultdict(dict), defaultdict(dict)
    for q, s in links:
        gq, gs = q_bed[q], s_bed[s]
        q_raw[chrom_to_sec[gq["chrom"]]][fam_q[q]] = (gq["start"] + gq["end"]) // 2
        s_raw[chrom_to_sec[gs["chrom"]]][s_labels[s]] = (gs["start"] + gs["end"]) // 2

    def deoverlap(items, csize, sdeg):
        items_s = sorted(items, key=lambda x: (x[1] not in priority_lbls, x[0]))
        kept = []
        for pos, lbl in items_s:
            ang = (pos / max(1, csize)) * sdeg
            if all(abs(ang - ka) >= 2.5 for _, _, ka in kept):
                kept.append((pos, lbl, ang))
        kept.sort(key=lambda x: x[0])
        return [(p, l) for p, l, _ in kept]

    for sector in circos.sectors:
        sn = sector.name
        is_q = sn.startswith(f"{q_sp}_")
        trk = sector.add_track((78, 83))
        trk.axis(fc=sec_colors[sn], ec="#1e293b", lw=0.8)
        sector.text(sn.split("_")[-1], r=71, size=8.0, fontweight="bold", color="#991B1B" if is_q else "#115E59")

        raw_d = q_raw[sn] if is_q else s_raw[sn]
        sdeg = (sector_sizes[sn] / total_bp) * usable_deg
        clean = deoverlap([(p, l) for l, p in raw_d.items()], sector_sizes[sn], sdeg)
        if clean:
            trk.xticks([p for p, _ in clean], [l for _, l in clean], outer=True,
                       label_orientation="vertical", tick_length=2.2, label_size=5.8, label_margin=0.7,
                       line_kws=dict(color="#DC2626" if is_q else "#0F766E", lw=0.7),
                       text_kws=dict(color="#991B1B" if is_q else "#115E59", fontweight="bold"))

    with open(simple_f) as sfh:
        for line in sfh:
            if not line.strip() or line.startswith("#"):
                continue
            q1, q2, s1, s2 = line.strip().split("\t")[:4]
            if q1 in q_bed and q2 in q_bed and s1 in s_bed and s2 in s_bed:
                gq1, gq2, gs1, gs2 = q_bed[q1], q_bed[q2], s_bed[s1], s_bed[s2]
                if gq1["chrom"] == gq2["chrom"] and gs1["chrom"] == gs2["chrom"]:
                    circos.link(
                        (chrom_to_sec[gq1["chrom"]], min(gq1["start"], gq2["start"]), max(gq1["end"], gq2["end"])),
                        (chrom_to_sec[gs1["chrom"]], min(gs1["start"], gs2["start"]), max(gs1["end"], gs2["end"])),
                        color="#CBD5E1", alpha=0.32, lw=0
                    )

    for q, s in links:
        gq, gs = q_bed[q], s_bed[s]
        is_f = (q == focal_meta["clean_id"])
        circos.link(
            (chrom_to_sec[gq["chrom"]], gq["start"], gq["end"]),
            (chrom_to_sec[gs["chrom"]], gs["start"], gs["end"]),
            color="#D90429" if is_f else "#EF4444",
            ec="#8D0801" if is_f else "#DC2626",
            lw=1.8 if is_f else 0.85,
            alpha=0.95 if is_f else 0.70
        )

    fig = circos.plotfig(figsize=(10.5, 10.5), dpi=300)
    ax = fig.gca()
    lbl_desc = f"'{family_kw}' Family Pairs" if family_kw else "Syntenic Landmark Pairs"
    ax.legend(handles=[
        patches.Patch(facecolor="#E63946", edgecolor="#1e293b", label=f"{q_sp} Chromosomes"),
        patches.Patch(facecolor="#2A9D8F", edgecolor="#1e293b", label=f"{s_sp} Chromosomes"),
        patches.Patch(facecolor="#CBD5E1", alpha=0.5, label="Genome-Wide Collinear Blocks"),
        patches.Patch(facecolor="#EF4444", edgecolor="#8D0801", label=f"Highlighted {lbl_desc} (n = {len(links)})")
    ], loc="lower center", bbox_to_anchor=(0.5, -0.08), ncol=2, frameon=True, fontsize=8.5)

    png_out = os.path.join(results_dir, "circos_synteny.png")
    pdf_out = os.path.join(results_dir, "circos_synteny.pdf")
    fig.savefig(pdf_out, dpi=300, bbox_inches="tight")
    fig.savefig(png_out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return png_out, len(links)

# -------------------------------------------------------------------------
# MAIN CONTROLLER
# -------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="Universal Zero-to-End Synteny Pipeline")
    parser.add_argument("--samples", default="", help="Path to samples.tsv (optional if --auto_taxon is used)")
    parser.add_argument("--auto_taxon", default="", help="Auto-fetch up to --max_samples annotated genomes for this NCBI Taxon ID")
    parser.add_argument("--max_samples", type=int, default=100, help="Maximum genomes to fetch when using --auto_taxon")
    parser.add_argument("--workspace", default=os.path.expanduser("~/projects/universal_synteny"))
    parser.add_argument("--mode", choices=["chain", "reference", "all_vs_all"], default="reference")
    parser.add_argument("--focal_gene", default="", help="Target gene ID/name for single-gene micro-synteny")
    parser.add_argument("--family_keyword", default="", help="Keyword to highlight in Circos plot (e.g. 'NAC', 'effector', 'kinase')")
    parser.add_argument("--threads", type=int, default=32)
    parser.add_argument("--max_karyotype_tracks", type=int, default=15)
    args = parser.parse_args()

    raw_dir = os.path.join(args.workspace, "raw_data")
    work_dir = os.path.join(args.workspace, "work")
    res_dir = os.path.join(args.workspace, "results")
    for d in (raw_dir, work_dir, res_dir):
        os.makedirs(d, exist_ok=True)

    samples = []
    if args.auto_taxon:
        auto_tsv = os.path.join(args.workspace, "auto_samples.tsv")
        print(f"[STAGE 0] Querying NCBI for up to {args.max_samples} annotated genomes (Taxon: {args.auto_taxon})...")
        res = run_cmd(["datasets", "summary", "genome", "taxon", str(args.auto_taxon), "--annotated", "--as-json-lines"])
        rows = []
        for line in res.stdout.splitlines():
            if not line.strip():
                continue
            d = json.loads(line)
            acc = d.get("accession", "")
            org = d.get("organism", {}).get("infraspecific_names", {}).get("strain", "") or acc
            clean = "Sp_" + "".join(c if c.isalnum() else "_" for c in org).strip("_")
            if acc:
                rows.append((clean, acc))
        rows.sort(key=lambda x: (not x[1].startswith("GCF_"), x[0]))
        seen_names, seen_bases = set(), set()
        with open(auto_tsv, "w") as out:
            out.write("sample_id\tsource\tgff_path\tfaa_path\n")
            for name, acc in rows:
                acc_num = acc.split("_", 1)[-1].split(".")[0]
                if acc_num in seen_bases:
                    continue
                seen_bases.add(acc_num)
                uid = name if name not in seen_names else f"{name}_{acc.split('.')[0]}"
                if uid not in seen_names and len(seen_names) < args.max_samples:
                    seen_names.add(uid)
                    out.write(f"{uid}\t{acc}\t-\t-\n")
                    samples.append({"sample_id": uid, "source": acc, "gff_path": "-", "faa_path": "-"})
        print(f"  [OK] Selected {len(samples)} genomes -> {auto_tsv}")
    elif args.samples and os.path.exists(args.samples):
        with open(args.samples) as sfh:
            for row in csv.DictReader(sfh, delimiter="\t"):
                if row.get("sample_id") and not row["sample_id"].startswith("#"):
                    samples.append({k: v.strip() for k, v in row.items()})
    else:
        raise FileNotFoundError("Provide a valid --samples TSV file or pass --auto_taxon <TAXON_ID>.")

    if not samples:
        raise ValueError("0 valid genomes found in input. Check your Taxon ID or samples.tsv.")

    print(f"[STAGE 1] Fetching/verifying {len(samples)} genome(s)...")
    with ThreadPoolExecutor(max_workers=max(1, min(4, len(samples)))) as pool:
        for fut in as_completed([pool.submit(fetch_genome, s, raw_dir) for s in samples]):
            print(f"  [OK] {fut.result()[0]}")

    print("[STAGE 2] Standardizing proteomes (1 longest isoform/gene) & chromosomes...")
    meta_list, focal_meta = [], None
    for idx, s in enumerate(samples):
        sid = s["sample_id"]
        info = prepare_jcvi_inputs(
            sid, os.path.join(raw_dir, f"{sid}.gff3"), os.path.join(raw_dir, f"{sid}.faa"),
            work_dir, focal_query=args.focal_gene if idx == 0 else "", family_kw=args.family_keyword
        )
        meta_list.append(info)
        if idx == 0:
            focal_meta = info["focal_hit"]
        print(f"  [OK] {sid}: {len(info['chroms'])} chromosomes/contigs | {info['gene_count']:,} unique genes")

    beds_data = {m["sample_id"]: load_bed_records(m["sample_id"], work_dir) for m in meta_list}
    if not focal_meta:
        aid = meta_list[0]["sample_id"]
        fg = beds_data[aid][0]
        pick = fg[min(10, len(fg) // 2)]
        focal_meta = {
            "species": aid, "query": pick["id"].split("_", 1)[-1], "clean_id": pick["id"],
            "chrom": pick["chrom"], "start": pick["start"] + 1, "end": pick["end"], "strand": pick["strand"]
        }

    meta_list = [m for m in meta_list if m["gene_count"] > 0]
    if len(meta_list) > 2:
        meta_list = [meta_list[0]] + sorted(meta_list[1:], key=lambda m: m["gene_count"], reverse=True)
    if not meta_list:
        raise RuntimeError("0 valid annotated genomes remained after filtering.")
    print(f"[STAGE 3] Indexing DIAMOND & running synteny chaining across {len(meta_list)} valid genome(s)...")
    for m in meta_list:
        sid = m["sample_id"]
        if not os.path.exists(os.path.join(work_dir, f"{sid}.dmnd")):
            run_cmd(["diamond", "makedb", "--in", f"{sid}.pep", "-d", sid, "--quiet"], cwd=work_dir)

    ids = [m["sample_id"] for m in meta_list]
    gcounts = {m["sample_id"]: m["gene_count"] for m in meta_list}

    if len(ids) == 1:
        print("  [INFO] Single-genome mode detected -> running intra-genomic self-synteny (WGD paralog detection).")
        pairs = [(ids[0], ids[0])]
    elif args.mode == "chain":
        pairs = [(ids[i], ids[i + 1]) for i in range(len(ids) - 1)]
    elif args.mode == "reference":
        pairs = [(ids[0], ids[i]) for i in range(1, len(ids))]
    else:
        pairs = [(ids[i], ids[j]) for i in range(len(ids)) for j in range(i + 1, len(ids))]

    # Ensure adjacent chain pairs also exist for top karyotype tracks so ribbons connect all rows
    plot_meta = meta_list[:args.max_karyotype_tracks]
    plot_ids = [m["sample_id"] for m in plot_meta]
    pair_set = set(pairs)
    for i in range(len(plot_ids) - 1):
        if (plot_ids[i], plot_ids[i + 1]) not in pair_set:
            pairs.append((plot_ids[i], plot_ids[i + 1]))
            pair_set.add((plot_ids[i], plot_ids[i + 1]))

    summary_rows = []
    for q_sp, s_sp in pairs:
        _, anc_f, _, min_sz, depth_str = run_pairwise_synteny(
            q_sp, s_sp, gcounts[q_sp], gcounts[s_sp], work_dir, args.threads, "1e-10", "0.7"
        )
        blocks = parse_anchors(anc_f)
        tot_anc = sum(len(b) for b in blocks)
        uq = {q for b in blocks for q, _ in b}
        us = {s for b in blocks for _, s in b}
        summary_rows.append({
            "Query": q_sp, "Subject": s_sp,
            "Query_Genes": gcounts[q_sp], "Subject_Genes": gcounts[s_sp],
            "Total_Syntenic_Anchors": tot_anc,
            "Unique_Query_Conserved": len(uq),
            "Unique_Query_Conserved_Pct": round(min(100.0, len(uq) / max(1, gcounts[q_sp]) * 100), 2),
            "Unique_Subject_Conserved": len(us),
            "Unique_Subject_Conserved_Pct": round(min(100.0, len(us) / max(1, gcounts[s_sp]) * 100), 2),
            "Syntenic_Blocks": len(blocks),
            "Largest_Block_Genes": max((len(b) for b in blocks), default=0),
            "Syntenic_Depth": depth_str
        })
        print(f"  [OK] {q_sp} vs {s_sp}: {tot_anc:,} anchors in {len(blocks)} blocks ({summary_rows[-1]['Unique_Query_Conserved_Pct']}% conserved)")

    csv_path = os.path.join(res_dir, "universal_synteny_summary.csv")
    with open(csv_path, "w", newline="") as cfh:
        w = csv.DictWriter(cfh, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    # -------------------------------------------------------------------------
    # MULTI-PAGE RENDERING FOR ALL PLOTS (KARYOTYPE + MICRO-SYNTENY + CIRCOS)
    # -------------------------------------------------------------------------
    PAGE_BATCH = 10  # 10 strains per page keeps every chromosome & gene arrow crystal clear

    # 1. MULTI-PAGE MACRO KARYOTYPE (ALL STRAINS, 10 PER PAGE, REFERENCE-ANCHORED)
    print(f"[STAGE 4A] Rendering Multi-Page Macro Karyotype across all {len(meta_list)} genomes...")
    macro_all_pdf = os.path.join(res_dir, "karyotype_macro_all_pages.pdf")
    macro_page_pngs = []
    palette = ["#0072B2", "#009E73", "#D55E00", "#CC79A7", "#E69F00", "#56B4E9"]

    ref_m = meta_list[0]
    other_ms = meta_list[1:] if len(meta_list) > 1 else [ref_m]
    k_batches = [other_ms[i:i + (PAGE_BATCH - 1)] for i in range(0, len(other_ms), PAGE_BATCH - 1)]

    with PdfPages(macro_all_pdf) as pdf_k:
        for p_idx, batch in enumerate(k_batches, 1):
            page_meta = [ref_m] + batch if len(meta_list) > 1 else [ref_m]
            # Ensure adjacent pairs inside this page batch have .simple files computed
            for bi in range(len(page_meta) - 1):
                a_sp, b_sp = page_meta[bi]["sample_id"], page_meta[bi + 1]["sample_id"]
                if not os.path.exists(os.path.join(work_dir, f"{a_sp}.{b_sp}.simple")):
                    run_pairwise_synteny(a_sp, b_sp, page_meta[bi]["gene_count"], page_meta[bi + 1]["gene_count"],
                                         work_dir, args.threads, "1e-10", "0.7")

            with open(os.path.join(work_dir, "seqids"), "w") as sfh:
                for m in page_meta:
                    sfh.write(",".join(m["chroms"]) + "\n")

            n_p = len(page_meta)
            y_pos = [round(0.88 - i * (0.76 / max(1, n_p - 1)), 3) for i in range(n_p)]
            with open(os.path.join(work_dir, "layout"), "w") as lfh:
                lfh.write("# y, xstart, xend, rotation, color, label, va, bed\n")
                for i, m in enumerate(page_meta):
                    lfh.write(f" {y_pos[i]}, 0.14, 0.88, 0, {palette[i % len(palette)]}, {m['sample_id']}, top, {m['sample_id']}.bed\n")
                lfh.write("# edges\n")
                for i in range(n_p - 1):
                    a, b = page_meta[i]["sample_id"], page_meta[i + 1]["sample_id"]
                    if os.path.exists(os.path.join(work_dir, f"{a}.{b}.simple")):
                        lfh.write(f"e, {i}, {i + 1}, {a}.{b}.simple\n")

            p_png = os.path.join(res_dir, f"karyotype_macro_page_{p_idx:02d}.png")
            fig_h = max(5, int(1.55 * n_p))
            try:
                run_cmd([sys.executable, "-m", "jcvi.graphics.karyotype", "seqids", "layout",
                         f"--figsize=12x{fig_h}", "--dpi=300", "--format=png", "-o", p_png], cwd=work_dir)
                macro_page_pngs.append(p_png)
                img_arr = plt.imread(p_png)
                f_tmp, ax_tmp = plt.subplots(figsize=(12, fig_h), dpi=300)
                ax_tmp.imshow(img_arr)
                ax_tmp.axis("off")
                ax_tmp.set_title(f"Macro-Synteny Karyotype — Page {p_idx}/{len(k_batches)} ({page_meta[0]['sample_id']} + {len(batch)} strains)",
                                 fontsize=11, fontweight="bold", pad=8)
                pdf_k.savefig(f_tmp, bbox_inches="tight")
                plt.close(f_tmp)
            except Exception as e:
                print(f"  [WARN] Karyotype page {p_idx} skipped ({e})")

    # 2. MULTI-PAGE SINGLE-GENE MICRO-SYNTENY (ALL STRAINS, 10 PER PAGE)
    print(f"[STAGE 4B] Rendering Multi-Page Micro-Synteny around '{focal_meta['query']}' across all {len(meta_list)} genomes...")
    micro_all_pdf = os.path.join(res_dir, "microsynteny_all_pages.pdf")
    micro_page_pngs = []
    all_pairs_updated = []
    for fn in os.listdir(work_dir):
        if fn.endswith(".anchors") and os.path.getsize(os.path.join(work_dir, fn)) > 0:
            parts = fn[:-8].split(".")
            if len(parts) == 2:
                all_pairs_updated.append((parts[0], parts[1]))

    anchor_win, anchor_orths = [], {}
    m_batches = [other_ms[i:i + (PAGE_BATCH - 1)] for i in range(0, len(other_ms), PAGE_BATCH - 1)]
    with PdfPages(micro_all_pdf) as pdf_m:
        for p_idx, batch in enumerate(m_batches, 1):
            sub_ids = [ref_m["sample_id"]] + [m["sample_id"] for m in batch] if len(meta_list) > 1 else [ref_m["sample_id"]]
            p_png, aw, ao = plot_multi_track_microsynteny(
                sub_ids, beds_data, all_pairs_updated, focal_meta, res_dir, work_dir, max_tracks=len(sub_ids)
            )
            if p_idx == 1:
                anchor_win, anchor_orths = aw, ao
            if p_png and os.path.exists(p_png):
                page_micro_png = os.path.join(res_dir, f"microsynteny_page_{p_idx:02d}.png")
                shutil.copyfile(p_png, page_micro_png)
                micro_page_pngs.append(page_micro_png)
                img_arr = plt.imread(page_micro_png)
                f_tmp, ax_tmp = plt.subplots(figsize=(13.5, max(4.5, 1.35 * len(sub_ids))), dpi=300)
                ax_tmp.imshow(img_arr)
                ax_tmp.axis("off")
                ax_tmp.set_title(f"Micro-Synteny Locus ({focal_meta['query']}) — Page {p_idx}/{len(m_batches)}",
                                 fontsize=11, fontweight="bold", pad=8)
                pdf_m.savefig(f_tmp, bbox_inches="tight")
                plt.close(f_tmp)

    # 3. MULTI-PAGE CIRCULAR CIRCOS PLOTS (EVERY PAIRWISE COMPARISON)
    print(f"[STAGE 4C] Rendering Multi-Page Circular Circos Plots across all {len(other_ms)} comparisons...")
    circos_all_pdf = os.path.join(res_dir, "circos_all_pages.pdf")
    circos_page_pngs = []
    with PdfPages(circos_all_pdf) as pdf_c:
        for p_idx, subj_m in enumerate(other_ms, 1):
            pair_meta = [ref_m, subj_m]
            c_png, n_links = plot_circular_circos(pair_meta, work_dir, res_dir, focal_meta, args.family_keyword)
            if c_png and os.path.exists(c_png):
                page_circos_png = os.path.join(res_dir, f"circos_page_{p_idx:02d}_{subj_m['sample_id']}.png")
                shutil.copyfile(c_png, page_circos_png)
                circos_page_pngs.append((subj_m["sample_id"], page_circos_png, n_links))
                img_arr = plt.imread(page_circos_png)
                f_tmp, ax_tmp = plt.subplots(figsize=(10.5, 10.5), dpi=300)
                ax_tmp.imshow(img_arr)
                ax_tmp.axis("off")
                ax_tmp.set_title(f"Circular Synteny ({ref_m['sample_id']} vs. {subj_m['sample_id']}) — Page {p_idx}/{len(other_ms)}",
                                 fontsize=11, fontweight="bold", pad=8)
                pdf_c.savefig(f_tmp, bbox_inches="tight")
                plt.close(f_tmp)

    # 4. COHORT-WIDE SYNTENIC CONSERVATION RANKING BAR CHART
    ref_rows = [r for r in summary_rows if r["Query"] == ids[0]]
    ref_rows.sort(key=lambda x: x["Unique_Query_Conserved_Pct"], reverse=True)
    cohort_png = os.path.join(res_dir, "cohort_conservation_ranking.png")
    cohort_pdf = os.path.join(res_dir, "cohort_conservation_ranking.pdf")
    if ref_rows:
        fig_w = max(12, min(28, len(ref_rows) * 0.25))
        fig, ax = plt.subplots(figsize=(fig_w, 5.5), dpi=300)
        names = [r["Subject"] for r in ref_rows]
        pcts = [r["Unique_Query_Conserved_Pct"] for r in ref_rows]
        colors = ["#0072B2" if p >= 70 else ("#009E73" if p >= 30 else "#E69F00") for p in pcts]
        ax.bar(range(len(names)), pcts, color=colors, edgecolor="#1e293b", linewidth=0.4)
        ax.set_xticks(range(len(names)))
        ax.set_xticklabels(names, rotation=90, fontsize=6.5 if len(names) > 30 else 8.5)
        ax.set_ylabel(f"Conserved {ids[0]} Genes (%)", fontsize=10, fontweight="bold")
        ax.set_title(f"Pan-Cohort Syntenic Conservation Across All {len(ref_rows)} Comparisons (Reference: {ids[0]})", fontsize=12, fontweight="bold")
        ax.set_ylim(0, 105)
        ax.grid(axis="y", linestyle="--", alpha=0.4)
        ax.legend(handles=[
            patches.Patch(facecolor="#0072B2", label="High Collinearity (>=70% Chromosome-Level)"),
            patches.Patch(facecolor="#009E73", label="Moderate Collinearity (30-70%)"),
            patches.Patch(facecolor="#E69F00", label="Fragmented Draft Assembly (<30%)")
        ], loc="upper right", frameon=True, fontsize=8.5)
        plt.tight_layout()
        plt.savefig(cohort_pdf, dpi=300, bbox_inches="tight")
        plt.savefig(cohort_png, dpi=300, bbox_inches="tight")
        plt.close()

    # 5. BUILD COMPLETE MULTI-PAGE HTML REPORT EMBEDDING ALL PAGES OF ALL PLOTS
    local_rows = ""
    for g in anchor_win:
        orth_str = ", ".join(f"{sp}:{oid.split('_',1)[-1]}" for sp, oid in anchor_orths.get(g["id"], [])) or "—"
        is_f = (g["id"] == focal_meta["clean_id"])
        role = "FOCAL TARGET GENE" if is_f else ("Conserved Core Anchor" if g["id"] in anchor_orths else "Accessory / PAV Gene")
        st = 'style="background:#fee2e2;font-weight:bold;"' if is_f else ""
        local_rows += f"<tr {st}><td>{g['id'].split('_',1)[-1]}</td><td>{g['chrom']}:{g['start']:,}-{g['end']:,}</td><td>{g['strand']}</td><td>{orth_str[:120]}{'...' if len(orth_str)>120 else ''}</td><td>{role}</td></tr>"

    sum_rows_html = "".join(
        f"<tr><td><strong>{r['Query']} &rarr; {r['Subject']}</strong></td><td>{r['Query_Genes']:,}</td>"
        f"<td>{r['Total_Syntenic_Anchors']:,}</td><td>{r['Unique_Query_Conserved']:,} (<strong>{r['Unique_Query_Conserved_Pct']}%</strong>)</td>"
        f"<td>{r['Syntenic_Blocks']}</td><td>{r['Largest_Block_Genes']}</td><td><code>{r['Syntenic_Depth']}</code></td></tr>"
        for r in summary_rows
    )

    macro_pages_html = "".join(
        f'<div class="fig"><h4>Macro-Synteny Karyotype — Page {i}/{len(macro_page_pngs)}</h4>'
        f'<img src="data:image/png;base64,{img_b64(p)}"></div>'
        for i, p in enumerate(macro_page_pngs, 1)
    )
    micro_pages_html = "".join(
        f'<div class="fig"><h4>Micro-Synteny Around <code>{focal_meta["query"]}</code> — Page {i}/{len(micro_page_pngs)}</h4>'
        f'<img src="data:image/png;base64,{img_b64(p)}"></div>'
        for i, p in enumerate(micro_page_pngs, 1)
    )
    circos_pages_html = "".join(
        f'<div class="fig"><h4>Circular Synteny ({ref_m["sample_id"]} vs. {sp_n}) — Page {i}/{len(circos_page_pngs)} (n = {nl} highlighted links)</h4>'
        f'<img src="data:image/png;base64,{img_b64(p)}" style="max-width:780px;"></div>'
        for i, (sp_n, p, nl) in enumerate(circos_page_pngs, 1)
    )

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>Complete Multi-Page Synteny Report ({len(meta_list)} Genomes)</title>
<style>
  body {{ font-family: 'Segoe UI', Roboto, Arial, sans-serif; max-width: 1280px; margin: 0 auto; padding: 30px; background: #f8fafc; color: #1e293b; line-height: 1.6; }}
  h1 {{ color: #0f172a; border-bottom: 3px solid #0072B2; padding-bottom: 10px; }}
  h2 {{ color: #0f172a; border-left: 4px solid #0072B2; padding-left: 12px; margin-top: 32px; }}
  h4 {{ color: #0072B2; margin: 18px 0 8px 0; }}
  .card {{ background: #fff; border: 1px solid #e2e8f0; border-radius: 8px; padding: 24px; margin-bottom: 24px; box-shadow: 0 1px 3px rgba(0,0,0,0.06); }}
  .fig {{ text-align: center; margin: 18px 0; padding-bottom: 16px; border-bottom: 1px dashed #cbd5e1; }}
  .fig img {{ max-width: 100%; border: 1px solid #cbd5e1; border-radius: 4px; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 13px; margin-top: 12px; }}
  th, td {{ padding: 8px 10px; border-bottom: 1px solid #e2e8f0; text-align: left; }}
  th {{ background: #0f172a; color: #fff; }}
</style>
</head>
<body>
<h1>Universal Multi-Page Comparative Synteny Report ({len(meta_list)} Genomes | Focal Gene: <code>{focal_meta['query']}</code>)</h1>

<div class="card">
  <h2>Section 0: Pan-Cohort Syntenic Conservation Across All {len(meta_list)} Genomes</h2>
  <div class="fig"><img src="data:image/png;base64,{img_b64(cohort_png)}"></div>
</div>

<div class="card">
  <h2>Section 1: Complete Multi-Page Macro-Synteny Karyotype ({len(macro_page_pngs)} Pages — All {len(meta_list)} Genomes)</h2>
  {macro_pages_html}
</div>

<div class="card">
  <h2>Section 2: Complete Multi-Page Single-Gene Micro-Synteny ({len(micro_page_pngs)} Pages — All {len(meta_list)} Genomes)</h2>
  {micro_pages_html}
  <table>
    <thead><tr><th>Reference Gene</th><th>Coordinates</th><th>Strand</th><th>Orthologs Across Cohort</th><th>Status</th></tr></thead>
    <tbody>{local_rows}</tbody>
  </table>
</div>

<div class="card">
  <h2>Section 3: Complete Multi-Page Circular Circos Plots ({len(circos_page_pngs)} Pages — Every Genome Pair)</h2>
  {circos_pages_html}
</div>

<div class="card">
  <h2>Section 4: Quantitative Pairwise Synteny Metrics (All Comparisons)</h2>
  <table>
    <thead><tr><th>Comparison</th><th>Query Genes</th><th>Total Anchors</th><th>Unique Query Conserved</th><th>Blocks</th><th>Largest Block</th><th>Syntenic Depth</th></tr></thead>
    <tbody>{sum_rows_html}</tbody>
  </table>
</div>
</body>
</html>"""

    html_path = os.path.join(res_dir, "synteny_publication_report.html")
    with open(html_path, "w") as hfh:
        hfh.write(html)

    print("\n============================================================")
    print(f"[COMPLETE] Multi-Page Publication Suite Ready in: {res_dir}/")
    print(f"  1. All-Strains Macro PDF   : {macro_all_pdf} ({len(macro_page_pngs)} pages)")
    print(f"  2. All-Strains Micro PDF   : {micro_all_pdf} ({len(micro_page_pngs)} pages)")
    print(f"  3. All-Pairs Circos PDF    : {circos_all_pdf} ({len(circos_page_pngs)} pages)")
    print(f"  4. Cohort Ranking Chart    : {cohort_pdf}")
    print(f"  5. Full Multi-Page HTML    : {html_path}")
    print(f"  6. Summary CSV             : {csv_path}")
    print("============================================================")

if __name__ == "__main__":
    main()
