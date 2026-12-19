"""Create a standalone English report after analyze.py and diagnose.js."""

import json
from argparse import ArgumentParser
from html import escape
from pathlib import Path

import pandas as pd


def table(headings, rows):
    head = "".join(f"<th>{escape(str(x))}</th>" for x in headings)
    body = "".join(
        "<tr>" + "".join(f"<td>{escape(str(x))}</td>" for x in row) + "</tr>"
        for row in rows
    )
    return f'<div class="scroll"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def render(folder):
    def read(name):
        return pd.read_csv(folder / (name + ".csv"))

    end, effects, topology, frc = map(read, ["endpoints", "effects", "topology", "frc"])
    series = read("timecourses")
    last = topology[topology.seconds == 21600]
    keys = ["F", "P", "M"]
    merged = end.merge(last, how="inner", on=keys, validate="1:1")
    if (
        len(merged) != 12
        or len(end) != 12
        or len(topology) != 84
        or len(series) != 444
        or (end.duration != 360).any()
    ):
        raise ValueError("Run the complete 12-condition, 6-hour analysis first")
    if (
        not (merged.tissue70_count == merged.tissue_count).all()
        or not (merged.all70_count == merged.all_count).all()
    ):
        raise ValueError("Coordinate replay disagrees with the endpoint counts")
    data = merged.sort_values(["M", "P", "F"]).to_json(
        orient="records", double_precision=6
    )
    stable = int((end.tissue >= 120).sum())
    whole = int((end["all"] >= 120).sum())
    bridges = int(last.external_bridge.sum())
    shifted = int((last.shifted_giant != last.tissue_giant).sum())
    face = int((last.face_only_giant != last.tissue_giant).sum())
    initial = series[series.time_s == 0]
    final = series[series.time_s == 21600]
    initial_share = (initial.B / (initial.B + initial["T"])).mean()
    bshare = final.B / (final.B + final["T"])
    change = int(((final.volume - 0.99**3).abs() < 1e-8).sum())
    adjusted_two = int((last.adjusted_count == 2).sum())

    def streaks(f, p):
        subset = merged[(merged.F == f) & (merged.P == p)].sort_values("M")
        return ", ".join(str(int(x)) for x in subset.tissue)

    net = table(
        [
            "F",
            "Nodes",
            "Edges",
            "Degree SD",
            "Link µm",
            "Longest µm",
            "Blood µm",
            "Sinus µm",
        ],
        [
            [
                int(r.F),
                int(r.nodes),
                int(r.edges),
                f"{r.degree_sd:.2f}",
                f"{r.mean_link_um:.2f}",
                f"{r.max_link_um:.2f}",
                f"{r.blood_distance_um:.2f}",
                f"{r.sinus_distance_um:.2f}",
            ]
            for r in frc.itertuples()
        ],
    )
    paired = []
    for name in keys:
        d = effects[effects.factor == name]
        paired.append(
            [
                name,
                len(d),
                f"{d.tissue.mean():+.1f}",
                f"{d['all'].mean():+.1f}",
                f"{d.tissue.min():+.0f} to {d.tissue.max():+.0f}",
                int((d.tissue < 0).sum()),
                int((d.tissue > 0).sum()),
            ]
        )
    contrasts = table(
        [
            "Factor",
            "Pairs",
            "Tissue Δ min",
            "Whole Δ min",
            "Tissue range",
            "Shorter",
            "Longer",
        ],
        paired,
    )
    masks = table(
        ["B threshold", "Tissue ≥2 h", "Whole ≥2 h", "Tissue giant", "Whole giant"],
        [
            [
                str(level) + "%",
                *(
                    int((end[f"{support}{level}_minutes"] >= 120).sum())
                    for support in ["tissue", "all"]
                ),
                *(
                    int(end[f"{support}{level}_giant"].sum())
                    for support in ["tissue", "all"]
                ),
            ]
            for level in (65, 70, 75)
        ],
    )

    def percentage(v):
        return "—" if pd.isna(v) else f"{v:.1%}"

    bridge = table(
        [
            "F · P · M",
            "Tissue saddle",
            "Whole saddle",
            "External bridge",
            "Tissue peaks",
            "Shifted",
            "Face only",
        ],
        [
            [
                f"{r.F} · {r.P} · {r.M}",
                percentage(r.tissue_saddle),
                percentage(r.all_saddle),
                "—"
                if pd.isna(r.external_bridge)
                else "Yes"
                if r.external_bridge
                else "No",
                r.tissue_count,
                r.shifted_count,
                r.face_only_count,
            ]
            for r in merged.itertuples()
        ],
    )
    text = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Lymphverve · Follicle persistence</title><style>
*{{box-sizing:border-box}}body{{margin:auto;padding:28px 5vw 54px;max-width:1080px;font:16px/1.55 system-ui,sans-serif;color:#162d43;background:#f6f8fa}}
header{{border-bottom:1px solid #c4d4df;padding-bottom:18px;color:#37566a;font-size:13px}}
small{{letter-spacing:1.3px;font-weight:700;color:#007063}}h1{{font-size:clamp(31px,4vw,46px);line-height:1.12;letter-spacing:-1.4px;margin:14px 0}}
h2{{font-size:23px;letter-spacing:-.5px;margin:35px 0 8px}}p{{margin:10px 0 15px}}.cards{{display:flex;flex-wrap:wrap;gap:10px;margin:24px 0}}
.cards div{{flex:1 1 180px;background:#102738;padding:18px;color:#cce0ea;border-radius:10px;font-size:14px}}
.cards b{{display:block;color:#7fecd7;font-size:33px;font-variant-numeric:tabular-nums}}
.scroll{{overflow-x:auto;background:white;border:1px solid #cee0e6;border-radius:9px}}
table{{border-collapse:collapse;width:100%;font-size:14px;white-space:nowrap;font-variant-numeric:tabular-nums}}
th,td{{padding:9px 12px;text-align:right;border-bottom:1px solid #e6edf1}}th{{background:#eaf1f5;color:#3b596c}}
th:first-child,td:first-child{{text-align:left}}tr:last-child td{{border:0}}.bar{{min-width:148px;text-align:left}}i{{display:inline-block;height:9px;border-radius:2px;margin-right:8px}}
select{{padding:7px;background:white;border:1px solid #a0bac9;border-radius:6px;font:inherit}}label{{margin-right:12px;display:inline-block;margin-bottom:10px}}a{{color:#00675d}}footer{{margin-top:28px;color:#476372;font-size:14px}}@media print{{body{{padding:0;background:white}}.scroll{{break-inside:avoid}}th,td{{padding:4px 7px}}*{{print-color-adjust:exact}}}}
@media print{{
  body{{font-size:12.8px;line-height:1.34}}h1{{font-size:34px}}h2{{font-size:20px;margin:16px 0 8px}}
  .cards{{margin:16px 0}}.cards div{{font-size:12px;padding:13px}}.cards b{{font-size:28px}}
  .page{{break-before:page;margin-top:0}}.scroll{{overflow:visible}}table{{font-size:12px}}
  th,td{{padding:4px 7px}}p{{margin:6px 0 11px}}footer{{font-size:11px;margin-top:12px}}
}}
</style><header><small>LYMPHVERVE　/　10　 ·　 MOUSE LYMPH NODE</small><br>Lymphverve was created by Hyeonjun Jeon (KAIST).</header>
<h1>When do two B-rich regions stay separate?</h1>
<p>We ran twelve six-hour simulations of a 252 µm scaled mouse node without antigen, mature FDC clusters or prescribed B and T zones. At six hours, the observation region affected how often an FDC-associated pair met the two-hour criterion.</p>
<div class="cards"><div><b>{stable}/12</b>Persistent on tissue support</div><div><b>{whole}/12</b>Persistent on whole support</div><div><b>{bridges}/12</b>Connected via excluded probes</div></div>
<p>The model can maintain distinct regions under some conditions. This result depends on how the observer connects B-rich neighborhoods. The simulations cannot establish how often follicles persist in living mice.</p>
<h2>Compare matched runs</h2>
<p>F sets the initial stromal network, P sets nonstromal placement and M sets motion. Bars show the final uninterrupted streak, sampled every ten minutes. Teal marks ≥120 minutes. A zero can mean an interrupted track, an absent pair, or the first observation of a pair.</p>
<label>Support <select id="area"><option value="tissue">Tissue</option><option value="all">Whole</option></select></label>
<label>B fraction <select id="cut"><option>65</option><option selected>70</option><option>75</option></select>%</label>
<p id="status" aria-live="polite"></p>
<div class="scroll"><table><thead><tr><th>F · P · M</th><th>Final streak (min)</th><th>Peaks</th><th>Giant</th><th>FDC-like</th><th>Speed µm/min</th></tr></thead><tbody id="detail"></tbody></table></div>
<h2>What changed when placement varied?</h2>
<p>At the primary 70% tissue threshold, F302 with placement P301 gave final streaks of {streaks(302, 301)} minutes for motion seeds 301, 302 and 303. Keeping F302 and switching to P302 gave {streaks(302, 302)} minutes in the same order. For F301 the corresponding values were {streaks(301, 301)} and {streaks(301, 302)} minutes. The effect of initial placement depended on the FRC network.</p>
<h2 class="page">Which seed changed the result?</h2><p>Mean differences use 302 minus 301 with the other two factors held fixed. There are six comparisons each for F and P. Four M comparisons use 301 and 302. Motion 303 supplies a further replicate for F and P.</p>{contrasts}
<p>Both graphs contain the same number of nodes and edges. Their placement and edge lengths differ. Blood and sinus columns give the mean nonnegative grid distance at FRC positions. These are descriptive differences. Changing F changes more than one property at once, so it cannot isolate a causal effect of link length.</p>{net}
<h2>Does a bridge imply a single follicle?</h2>
<p>At 70%, {bridges} of twelve runs had two distinct large components on tissue support connected in the full graph via points excluded by the tissue mask. A 6 µm shift on all axes changed the endpoint giant flag in {shifted} runs. Face-only connectivity changed it in {face}. No cell positions were changed in these checks.</p>
{masks}
<p>The saddle is the strongest path between the same two 75% tissue cores, scored by its lowest B fraction. A value at or above 70% connects those cores at the default threshold. The external bridge column directly tests separate large components at 70%. A dash indicates too few separate components to test.</p>
{bridge}
<h2 class="page">Cell counts and tissue volume</h2>
<p>At six hours the agent count ranged from {int(final.N.min()):,} to {int(final.N.max()):,}. The global B share among lymphocytes changed from {initial_share:.1%} to {bshare.min():.1%}–{bshare.max():.1%}. The volume reached its imposed lower bound of 97.03% of the initial volume in {change} runs. These conditions limit interpretation as a steady adult node.</p>
<p>Holding the ratio between local and global B/T odds constant raised the final detection threshold to {last.adjusted_cut.min():.1%}–{last.adjusted_cut.max():.1%}. At that threshold, {adjusted_two} runs showed two large tissue components at six hours. This endpoint check does not test two-hour continuity or correct the dynamics for cell loss.</p>
<h2>Scope and quality checks</h2>
<p>Each run began with {int(series.N.iloc[0]):,} agents. Every run used the same physical and biochemical settings. No spatial RNA map was supplied. The observer checked proximity to FDC-like nodes, inner and outer B fractions, shape, separation and track continuity. Six hours of simulated time do not establish long-term stability. The two networks and twelve crossed runs are not independent animal replicates.</p>
<p>Across {len(series)} observations the largest relative fluid balance error was {end.max_flux_error.max():.2e}. Cell accounting passed. All {len(topology)} hourly exports were replayed and {int(topology.online_match.sum())} matched the online component counts and giant flags. These checks assess implementation consistency. The synthetic geometry, cell packing, temporal scales and effective rate constants need independent biological validation.</p>"""
    extra = folder / "conditions.json"
    if extra.exists():
        rows = json.loads(extra.read_text())
        observed = table(
            [
                "Condition",
                "Flow µm/s",
                "LEC PROX1",
                "Conductance",
                "Peak T score",
                "Peak B score",
            ],
            [
                [
                    r["scenario"],
                    *(
                        f"{r[k]:.5f}"
                        for k in [
                            "flow_um_s",
                            "LEC_Prox1",
                            "relative_conductance",
                            "T_max",
                            "B_max",
                        ]
                    ),
                ]
                for r in rows
            ],
        )
        text += f"""<h2>Short interventions</h2><p>Separate single-seed checks lasted {int(rows[0]["time"])} seconds each. The population condition labeled twin uses projected PBS expression. The challenge includes antigen and exploratory cytokine weights. Scores are relative maxima across cells at the last observation. These short runs cannot determine six-hour persistence or validate cell fates.</p>{observed}"""
    assays = folder / "assays.json"
    if assays.exists():
        tests = json.loads(assays.read_text())
        if {"control", "IFNg", "Th2", "IL17direct", "IL17epithelial", "VEGF"}.issubset(
            tests
        ):
            text += f"""<h2>Endothelium and molecular response</h2>
            <p>In the separate 24-hour virtual assay, relative PROX1 was {tests["control"]["prox1"]:.3f} under control conditions, {tests["IFNg"]["prox1"]:.3f} with IFN-γ, {tests["Th2"]["prox1"]:.3f} with IL-4/13 and {tests["IL17direct"]["prox1"]:.3f} with direct IL-17A input. The alternative epithelial VEGF relay was evaluated outside the node. These tests confirm that the code follows its assigned response directions.</p>"""
    omics = folder / "omics.json"
    if omics.exists():
        fit = json.loads(omics.read_text()).get("fit", {})
        if fit.get("mode") == "cross-sectional":
            text += f"""<p>Cross-sectional RNA regression used {fit["train"]:,} training cells and {fit["test"]:,} held-out cells for {fit["targets"]:,} targets. The log1p(CP10K) RMSE was {fit["rmse"]:.6f} compared with {fit["type_only_rmse"]:.6f} using type alone. The small difference does not establish predictive value for simulated trajectories. Snapshot estimates have no feedback in this experiment.</p>"""
    md = folder / "molecular.json"
    if md.exists():
        models = json.loads(md.read_text())
        if models:
            text += f"""<p>The separate OpenMM pilot covered {len(models)} mouse structures for at least {min(row["duration_ps"] for row in models):.2f} ps each. Coarse Cα diffusion estimates cannot establish binding affinities or kinase activity. The baseline runs used no MD-derived delays.</p>"""
    return (
        text
        + """<footer><a href="https://github.com/3scape43veryth1ng/Lymphverve/blob/main/NETWORK.md">Methods and reproduction guide</a> · Retain the creator credit with shared figures and results.</footer>
<script>const runs="""
        + data.replace("<", "\\u003c")
        + """;
const get=id=>document.getElementById(id)
function draw(){
 const key=get('area').value+get('cut').value+'_'
 let n=0
 get('detail').replaceChildren()
 for(const r of runs){
   const row=get('detail').insertRow(), t=r[key+'minutes']
   if(t>=120)n++
   row.insertCell().textContent=[r.F,r.P,r.M].join(' · ')
   const cell=row.insertCell(),bar=document.createElement('i')
   cell.className='bar'
   bar.style.background=t>=120?'#0f9885':'#ce772a'
   bar.style.width=(70*t/360)+'%'
   cell.append(bar,String(t))
   for(const x of [r[key+'count'],r[key+'giant']?'Yes':'No',r.fdc,r.speed.toFixed(2)])row.insertCell().textContent=x
 }
 get('status').textContent=n+' of 12 runs met the criterion at this setting.'
}
get('area').onchange=get('cut').onchange=draw
draw()</script></html>"""
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=Path("v10/results"))
    folder = parser.parse_args().folder
    (folder / "report.html").write_text(render(folder), encoding="utf-8")
