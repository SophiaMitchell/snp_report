# Stage 9 — Render the interactive HTML report (all evidence settings precomputed; switching happens in the browser)
import os, re, json, math, hashlib, html as _h
import pandas as pd
RUN = os.environ["SNP_RUN"]
out = json.load(open(os.path.join(RUN, "cards_by_state.json")))
settings = json.load(open(os.path.join(RUN, "settings.json")))
bio = json.load(open(os.path.join(RUN, "biomarkers.json"))); ledger = json.load(open(os.path.join(RUN, "ledger.json")))
refs = json.load(open(os.path.join(RUN, "refs.json"))); snp_align = json.load(open(os.path.join(RUN, "snp_alignment.json")))
plus = json.load(open(os.path.join(RUN, "plus_strand.json")))
assoc = pd.read_json(os.path.join(RUN, "assoc_aligned.json"), dtype={"pmid": str, "p": str, "rf": str})
geno = pd.read_csv(os.path.join(RUN, "genotypes.csv"), dtype=str).fillna("")
STATES, NMIN = settings["STATES"], settings["NMIN_STEPS"]
esc = lambda s: _h.escape(str(s), quote=True); L2 = math.log2; fx = lambda v: f"{v:.2f}×"
CATS = ["Higher than average", "Slightly higher", "About average", "Slightly lower", "Lower than average", "Uncertain"]
ZONE = {"Higher than average": "hi", "Slightly higher": "shi", "About average": "avg", "Slightly lower": "slo", "Lower than average": "lo", "Uncertain": "avg"}
EVDOTS = {"Strong": "●●●", "Moderate": "●●○", "Limited": "●○○"}
SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
def fmt_p(p):
    m, e = p.split("e"); return f"{m}×10{e.translate(SUP)}"
cited = sorted(refs, key=lambda p: (refs[p]["first"].lower(), refs[p]["year"]))
REFNUM = {p: i + 1 for i, p in enumerate(cited)}
def who(p): r = refs[p]; return "IGAS Consortium" if "Ankylosing" in r["first"] else r["first"]
def short_ref(p):
    r = refs[p]; return f'{esc(who(p))} {r["year"]}' + (f', <i>{esc(r["journal"])}</i>' if r['journal'] else '') + f' <a href="#ref-{REFNUM[p]}">[{REFNUM[p]}]</a>'
def cite(text): return re.sub(r"\{ref:(\d+)\}", lambda m: f'<a href="#ref-{REFNUM[m.group(1)]}">[{REFNUM[m.group(1)]}]</a>', esc(text).replace("&#x27;", "'"))
DESC = {
 "Asthma (any age of onset)": "Long-term inflammation and narrowing of the airways, whatever the age it starts.",
 "Childhood-onset asthma": "Asthma that starts in childhood (studies use different age cut-offs).",
 "Adult-onset asthma": "Asthma first diagnosed in adulthood.",
 "Childhood asthma with severe attacks": "Early-childhood asthma with severe flare-ups, as defined in a Danish study.",
 "Allergic disease (hay fever, eczema and/or asthma)": "Hay fever, eczema and/or asthma analysed together; the source studies define the combination differently.",
 "Atopic eczema": "Itchy, inflamed skin linked to allergy (atopic dermatitis).",
 "Allergic sensitization": "Making allergy antibodies to common allergens such as pollen, dust mite or pets, measured by skin-prick or blood tests.",
 "Nasal polyps": "Soft growths in the nose and sinuses, usually with long-term sinus inflammation.",
 "Psoriasis": "Immune-driven skin disease with raised, scaly patches.",
 "Ankylosing spondylitis": "Inflammatory arthritis that mainly affects the spine.",
 "Ulcerative colitis": "Inflammatory bowel disease of the large intestine.",
 "Primary biliary cholangitis": "Autoimmune disease of the small bile ducts in the liver.",
 "Cervical cancer": "Cancer of the cervix; persistent HPV infection is the main cause.",
}
SHORT = {"Allergic disease (hay fever, eczema and/or asthma)": "Allergic disease (combined)", "Childhood asthma with severe attacks": "Childhood asthma, severe attacks"}

def disp(p):
    """Show every locus by its risk-raising allele (odds ratio above 1)."""
    try: ci = (float(p["ci_lower"]), float(p["ci_upper"])) if p["se_src"] == "95% CI" else None
    except (TypeError, ValueError): ci = None
    if p["OR"] >= 1: return dict(allele=p["effect_allele"], OR=p["OR"], copies=p["copies"], avg=2 * p["raf"], ci=ci, flipped=False)
    other = [a for a in p["ref_alt"] if a != p["effect_allele"]][0]
    return dict(allele=other, OR=1 / p["OR"], copies=2 - p["copies"], avg=2 - 2 * p["raf"], ci=(1 / ci[1], 1 / ci[0]) if ci else None, flipped=True)

def note_line(n):
    return f'{esc(who(n["pmid"]))} {refs[n["pmid"]]["year"]} ({n["cases"]:,} cases, p = {fmt_p(n["p"])}) for {esc(n["condition"].lower())} at {esc(n["locus"])}: {esc(n["reason"])}'

def flags_for(c):
    fl = []
    for p in c["parts"]:
        loc = esc(p["locus"])
        if p["relaxed"]: fl.append(f'{loc}: effect taken from {esc(who(p["pmid"]))} {refs[p["pmid"]]["year"]} ({p["cases"]:,} cases, p = {fmt_p(p["p"])}), which the smaller-studies setting added.')
        if p["cases"] < 2000: fl.append(f"{loc}: effect taken from a small study ({p['cases']:,} cases); first estimates of an effect often run high.")
        if p["raf_src"].startswith("gnomAD"): fl.append(f"{loc}: the study gave no allele frequency, so gnomAD v4 (all ancestries) sets the average.")
        if p["effect_allele"] != p["effect_allele_reported"]: fl.append(f"{loc}: the risk allele was reported as {p['effect_allele_reported']} (opposite DNA strand) and read as {p['effect_allele']} on the + strand.")
        if p["se_src"] == "p-value": fl.append(f"{loc}: no confidence interval was reported; uncertainty is estimated from the p-value.")
        if "European" not in p["ancestry"]: fl.append(f"{loc}: study population {esc(p['ancestry'])}; frequencies and effects may differ in other ancestries.")
        if "retraction" in refs[p["pmid"]]["notices"]: fl.append(f"{loc}: PubMed lists a RETRACTION of the source paper; don't rely on this result.")
        elif refs[p["pmid"]]["notices"]: fl.append(f"{loc}: PubMed lists a published correction to the source paper.")
        if p["raf"] and p["raf"] > 0.85 and p["OR"] >= 1.5:
            fl.append(f"{loc}: unusual record. The catalog names the common allele {esc(p['effect_allele'])} (about {100 * p['raf']:.0f}% of "
                      f"chromosomes) as the risk allele, with an odds ratio of {p['OR']:.2f} per copy. Mixed-up alleles, or an effect measured "
                      "under a recessive model, look like this; check the source paper before relying on this dial.")
    if c["ro_without_top"] is not None:
        tot = sum(abs(p["log_contrib"]) for p in c["parts"])
        if tot > 0 and abs(math.log(c["top_fold"])) / tot > 0.5:
            fl.append(f"Most of this result comes from one locus ({esc(c['top_locus'])}); without it the estimate is {fx(c['ro_without_top'])}.")
    leads = {p["pmid"] for p in c["parts"]}
    for n in c.get("notes", []):
        if n["kind"] == "out": fl.append("Left out by the smaller-studies setting: " + note_line(n) + ".")
        elif n["pmid"] not in leads: fl.append("Counted as support (a larger study leads this locus): " + note_line(n) + ".")
    return fl

def gauge_svg(c):
    cx, cy, r, sw = 110, 118, 88, 16
    def pt(v, rad):
        v = max(-1.0, min(1.0, v)); phi = math.pi * (1 - (v + 1) / 2); return cx + rad * math.cos(phi), cy - rad * math.sin(phi)
    def arc(v1, v2, rad):
        (x1, y1), (x2, y2) = pt(v1, rad), pt(v2, rad); return f"M{x1:.2f},{y1:.2f} A{rad},{rad} 0 0 1 {x2:.2f},{y2:.2f}"
    cuts = [-1, L2(0.8), L2(1/1.1), L2(1.1), L2(1.25), 1]; names = ["lo", "slo", "avg", "shi", "hi"]; g = 0.012
    zones = "".join(f'<path d="{arc(a + g, b - g, r)}" class="arc z-{n}" stroke-width="{sw}"/>' for a, b, n in zip(cuts[:-1], cuts[1:], names))
    v, vlo, vhi = L2(c["ro"]), L2(c["lo"]), L2(c["hi"]); rr = r - sw / 2 - 7
    rng = f'<path d="{arc(max(vlo, -1), min(vhi, 1), rr)}" class="rng"/>' if vhi - vlo > 0.004 else ""
    nx, ny = pt(v, r - sw / 2 - 1); x05, _ = pt(-1, r); x2, _ = pt(1, r); x1, y1 = pt(0, r + sw / 2 + 6)
    label = f"Dial for {c['condition']}: {c['ro']:.2f} times the odds of an average genotype; 95% range {c['lo']:.2f} to {c['hi']:.2f}. {c['label']}."
    return (f'<svg class="gauge" viewBox="0 0 220 140" role="img" aria-label="{esc(label)}">{zones}{rng}'
            f'<line x1="{cx}" y1="{cy}" x2="{nx:.2f}" y2="{ny:.2f}" class="needle"/><circle cx="{cx}" cy="{cy}" r="5" class="hub"/>'
            f'<text x="{x05:.1f}" y="{cy + 17}" class="tick" text-anchor="middle">0.5×</text><text x="{x1:.1f}" y="{y1:.1f}" class="tick" text-anchor="middle">1×</text>'
            f'<text x="{x2:.1f}" y="{cy + 17}" class="tick" text-anchor="middle">2×</text><text x="{cx - 34}" y="{cy + 17}" class="tick" text-anchor="end">lower</text>'
            f'<text x="{cx + 34}" y="{cy + 17}" class="tick" text-anchor="start">higher</text></svg>')

def contrib_html(c):
    mx = max([abs(math.log(p["fold"])) for p in c["parts"]] + [math.log(1.25)]); rows = []
    for p in sorted(c["parts"], key=lambda p: -abs(p["log_contrib"])):
        d = disp(p); w = abs(math.log(p["fold"])) / mx * 50; cls = "hi" if p["fold"] > 1 else "lo"
        style = f"left:50%;width:{w:.2f}%" if p["fold"] > 1 else f"left:{50 - w:.2f}%;width:{w:.2f}%"
        tip = f"{p['locus']} · {p['rsid']} · genotype {p['genotype_plus']} · risk allele {d['allele']}: {d['copies']} copies (average {d['avg']:.2f}) · odds ratio {d['OR']:.2f} per copy → ×{p['fold']:.3f}"
        tag = ' <span class="tag">smaller study</span>' if p["relaxed"] else ""
        rows.append(f'<div class="crow" data-tip="{esc(tip)}" tabindex="0"><div class="clabel"><b>{esc(p["locus"])}{tag}</b>'
                    f'<span>{esc(p["rsid"])} · {esc(p["genotype_plus"])} · {d["copies"]} of 2 copies of risk allele {d["allele"]}</span></div>'
                    f'<div class="ctrack"><div class="czero"></div><div class="cbar {cls}" style="{style}"></div></div><div class="cval">×{p["fold"]:.2f}</div></div>')
    return '<div class="contrib"><div class="chead">What moves the dial (each locus, vs. average)</div>' + "".join(rows) + "</div>"

def detail_table(c):
    body = []
    for p in sorted(c["parts"], key=lambda p: -abs(p["log_contrib"])):
        d = disp(p); ci = f"{d['ci'][0]:.2f}–{d['ci'][1]:.2f}" if d["ci"] else "not reported"
        note = f'<br><span class="dim">study reported {p["effect_allele_reported"]} with OR {p["OR"]:.2f}</span>' if (d["flipped"] or p["effect_allele"] != p["effect_allele_reported"]) else ""
        linked = "<br><span class=dim>also in file: " + esc(", ".join(p["linked_snps"])) + "</span>" if p["linked_snps"] else ""
        body.append(f'<tr><td>{esc(p["locus"])}</td><td><a href="https://www.ebi.ac.uk/gwas/variants/{p["rsid"]}">{p["rsid"]}</a>{linked}</td>'
                    f'<td>{esc(p["genotype_file"])} → <b>{esc(p["genotype_plus"])}</b></td><td>{d["allele"]} · <b>{d["copies"]}</b>{note}</td>'
                    f'<td>{d["OR"]:.2f} <span class="dim">({ci})</span></td><td>{d["avg"]:.2f} <span class="dim">({esc(p["raf_src"])})</span></td>'
                    f'<td><b>×{p["fold"]:.3f}</b></td><td>{short_ref(p["pmid"])}<br><span class="dim">{p["cases"]:,} cases · {esc(p["ancestry"])[:60]} · '
                    f'<a href="https://www.ebi.ac.uk/gwas/studies/{p["gcst"]}">{p["gcst"]}</a> · p = {fmt_p(p["p"])}</span></td></tr>')
    return ('<details class="more"><summary>Details and sources</summary><div class="tscroll"><table><thead><tr><th>Locus</th><th>SNP used</th>'
            '<th>Genotype (file → + strand)</th><th>Risk allele · your copies</th><th>Odds ratio per copy (95% CI)</th><th>Average copies</th>'
            '<th>Effect on odds</th><th>Source study</th></tr></thead><tbody>' + "".join(body) + "</tbody></table></div></details>")

def card_html(c):
    z = ZONE[c["label"]]; absb = ""; compact = c["group"] == "single"
    if "abs" in c:
        pct = lambda v: v * 100 / 30 * 100
        absb = (f'<div class="abs"><div class="abs-row"><span>US adult average</span><div class="mtrack"><div class="mfill avgfill" style="width:{pct(c["baseline"]):.1f}%"></div></div><b>{c["baseline"]:.1%}</b></div>'
                f'<div class="abs-row"><span>This genotype</span><div class="mtrack"><div class="mfill z-{z}-bg" style="width:{pct(c["abs"]):.1f}%"></div>'
                f'<div class="mrange" style="left:{pct(c["abs_lo"]):.1f}%;width:{pct(c["abs_hi"]) - pct(c["abs_lo"]):.1f}%"></div></div><b>≈{c["abs"]:.0%}</b></div>'
                f'<div class="abs-row dim small"><span></span><div class="mscale"><span>0%</span><span>10%</span><span>20%</span><span>30%</span></div><span></span></div>'
                f'<p class="dim small">Estimated chance of ever being diagnosed: ≈{c["abs"]:.0%} (range {c["abs_lo"]:.0%}–{c["abs_hi"]:.0%}; outlined on the bar), '
                f'starting from {esc(c["baseline_src"])} <a href="#ref-cdc">[CDC]</a>.</p></div>')
    dxnote = ('<p class="dxnote small">Marked as diagnosed. The dial still shows this genotype\'s genetic tilt; '
              + ("the chance-of-diagnosis estimate no longer applies, so it is hidden." if "abs" in c else "a diagnosis doesn't change it.") + "</p>")
    fl = flags_for(c); flags = ("<ul class='flags'>" + "".join(f"<li>{f}</li>" for f in fl) + "</ul>") if fl else ""
    head = (f'<div class="chd"><div><h3>{esc(c["condition"])} <span class="dxbadge">Diagnosed</span></h3><p class="dim">{esc(DESC.get(c["condition"], ""))}</p></div>'
            f'<div class="badges"><span class="badge">Evidence: {c["evidence"]} <span aria-hidden="true">{EVDOTS[c["evidence"]]}</span></span>'
            f'<span class="badge">{c["n_loci"]} {"locus" if c["n_loci"] == 1 else "loci"}</span>'
            f'<label class="dxbox"><input type="checkbox" class="dx" data-anchor="{c["anchor"]}"> I\'ve been diagnosed with this</label></div></div>')
    dial = (f'<div class="dialbox">{gauge_svg(c)}<div class="big">{fx(c["ro"])}</div><div class="lab">{esc(c["label"])}</div>'
            f'<div class="dim small">odds vs. an average genotype<br>95% range {c["lo"]:.2f}–{c["hi"]:.2f}×</div></div>')
    if c["n_loci"] > 1: right = contrib_html(c)
    else:
        p = c["parts"][0]; d = disp(p); tag = ' <span class="tag">smaller study</span>' if p["relaxed"] else ""
        right = (f'<div class="single"><p><b>{esc(p["locus"])}</b>{tag} · {esc(p["rsid"])} · genotype <b>{esc(p["genotype_plus"])}</b></p>'
                 f'<p>{d["copies"]} of 2 copies of risk allele {d["allele"]} (average {d["avg"]:.2f}) · odds ratio {d["OR"]:.2f} per copy</p></div>')
    return (f'<article class="card{" compact" if compact else ""}" id="{c["anchor"]}" data-anchor="{c["anchor"]}" data-cat="{esc(c["label"])}">{head}'
            f'<div class="cbody">{dial}<div class="cright">{right}{absb}{dxnote}{flags}</div></div>{detail_table(c)}</article>')

SPANS = [(1.0, [(0.5, "0.5×"), (2/3, "0.67×"), (1, "1×"), (1.5, "1.5×"), (2, "2×")]),       # log2 half-width of the axis, and its ticks
         (math.log2(3), [(1/3, "0.33×"), (0.5, "0.5×"), (1, "1×"), (2, "2×"), (3, "3×")]),
         (2.0, [(0.25, "0.25×"), (0.5, "0.5×"), (1, "1×"), (2, "2×"), (4, "4×")]),
         (3.0, [(0.125, "0.125×"), (0.25, "0.25×"), (0.5, "0.5×"), (1, "1×"), (2, "2×"), (4, "4×"), (8, "8×")])]
REACH = max([abs(L2(c[k])) for st in out.values() for c in st["cards"] for k in ("ro", "lo", "hi")] + [0])   # same axis in every setting
AX, TICKS = next(((s, tk) for s, tk in SPANS if REACH <= s + 1e-9), SPANS[-1])
def forest_rows(cards):
    pos = lambda ro: (max(-AX, min(AX, L2(ro))) + AX) / (2 * AX) * 100
    grid = "".join(f'<div class="fgrid{" base" if t == 1 else ""}" style="left:{pos(t):.2f}%"></div>' for t, _ in TICKS)
    band = f'<div class="fband" style="left:{pos(1/1.1):.2f}%;width:{pos(1.1) - pos(1/1.1):.2f}%"></div>'
    html = []
    for g, title in (("multi", "Several loci"), ("single", "Single locus")):
        grp = [c for c in cards if c["group"] == g]
        if not grp: continue
        html.append(f'<div class="fgroup" data-group="{g}">{title.upper()}</div>')
        for c in grp:
            z = ZONE[c["label"]]
            tip = f'{c["condition"]}: {c["ro"]:.2f}× (95% range {c["lo"]:.2f}–{c["hi"]:.2f}) · {c["label"]} · {c["n_loci"]} {"locus" if c["n_loci"] == 1 else "loci"} · evidence {c["evidence"]}'
            html.append(f'<div class="frow" data-group="{g}" data-anchor="{c["anchor"]}" data-cat="{esc(c["label"])}" data-tip="{esc(tip)}" tabindex="0">'
                        f'<a class="fname" href="#{c["anchor"]}">{esc(SHORT.get(c["condition"], c["condition"] if len(c["condition"]) <= 34 else c["condition"][:32] + "…"))}<span class="dxmark">✓ diagnosed</span></a>'
                        f'<span class="fev">{EVDOTS[c["evidence"]]}</span><div class="ftrack">{band}{grid}'
                        f'<div class="fci" style="left:{pos(c["lo"]):.2f}%;width:{max(pos(c["hi"]) - pos(c["lo"]), 0.4):.2f}%"></div>'
                        f'<div class="fdot z-{z}-bg" style="left:{pos(c["ro"]):.2f}%"></div></div>'
                        f'<div class="fval"><b>{c["ro"]:.2f}×</b> ({c["lo"]:.2f}–{c["hi"]:.2f}) · {esc(c["label"])}</div></div>')
    ticks = "".join(f'<span style="left:{pos(t):.2f}%">{lab}</span>' for t, lab in TICKS)
    html.append(f'<div class="frow faxis"><span></span><span></span><div class="fticks">{ticks}</div><span></span></div>')
    return "".join(html)

def state_summary(st):
    if st == "std": return ""
    notes = out[st]["notes"]; ins = [n for n in notes if n["kind"] == "in"]; outs = [n for n in notes if n["kind"] == "out"]
    s = "<p><b>Added:</b> " + ("; ".join(note_line(n) for n in ins) if ins else "nothing at this size floor") + ".</p>"
    if outs: s += "<p><b>Left out:</b> " + "; ".join(note_line(n) for n in outs) + ".</p>"
    return s

card_store, states_data = {}, {}
for st in STATES:
    entries = []
    for c in out[st]["cards"]:
        h = card_html(c); k = hashlib.sha1(h.encode()).hexdigest()[:12]; card_store[k] = h
        entries.append(dict(anchor=c["anchor"], group=c["group"], cat=c["label"], key=k))
    states_data[st] = dict(cards=entries, forest=forest_rows(out[st]["cards"]), summary=state_summary(st))
DATA = dict(states=states_data, cardHtml=card_store, nmin=NMIN, cats=CATS)
print(len(card_store), "distinct card variants across", len(STATES), "settings;", {st: len(v["cards"]) for st, v in states_data.items()})
DATA_JSON = json.dumps(DATA).replace("</", "<\\/")
print("embedded data:", len(DATA_JSON) // 1024, "KB")
