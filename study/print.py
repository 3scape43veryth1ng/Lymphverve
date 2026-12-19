"""Render a Korean, self-contained report from the released CSVs and browser data."""

from pathlib import Path
import csv, sys, json, gzip, math, shutil
from playwright.sync_api import sync_playwright


def tablefile(s):
    with open("study/results/" + s + ".csv", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def decode(f):
    return json.loads(gzip.decompress(Path("study/assets/" + f).read_bytes()))


def num(a):
    return str(a) if a != "" else "–"


def one(f, p, m, control="base"):
    return f"fixed-{f}-{p}-{m}-{control}"


def native(s, m=None):
    return f"native-{s}-{s}-{m or s}-base"


def minutes(k, v="tissue", cut=70):
    z = lookup.get((k, v, cut))
    return int(z["minutes"]) if z else -1


def heat(n):
    return ("yes" if n >= 120 else "no", str(n) if n >= 0 else "–")


def table(h, rs, c=""):
    def cell(x):
        if isinstance(x, tuple):
            return f'<td class="{x[0]}">{x[1]}</td>'
        return "<td>" + str(x) + "</td>"

    return (
        '<table class="'
        + c
        + '"><thead><tr>'
        + "".join("<th>" + s + "</th>" for s in h.split("|"))
        + "</tr></thead><tbody>"
        + "".join("<tr>" + "".join(map(cell, r)) + "</tr>" for r in rs)
        + "</tbody></table>"
    )


def pg(n, k, title, lead, body):
    return f"""<section><header><b>Lymphverve　09</b><span>마우스 림프절　/　시드 교차 실험</span></header>
    <div class="content"><div class="eyebrow">{k}</div><h1>{title}</h1><p class="lead">{lead}</p>{body}</div>
    <footer><span>무항원 · 장축 252 µm · 축소 모형　|　모형 시간 기준</span><span>연구용 분석　　{n} / 6</span></footer></section>"""


D = tablefile("dual-endpoints")
lookup = {(r["id"], r["view"], int(r["cut"])): r for r in D}
probes = tablefile("probes")
A = decode("study.json.gz")
n302 = next(r for r in A["runs"] if r["id"] == native(302))
ids = [301, 302]


def sliced(j):
    import struct

    q = next(i for i, x in enumerate(n302["series"]) if x["t"] == 340)
    b = gzip.decompress(Path("study/assets/" + n302["id"] + ".bin.gz").read_bytes())
    M = len(probes)
    objs = []
    for i, r in enumerate(probes):
        x, y, z = [int(r[k]) for k in "xyz"]
        if z != 36:
            continue
        B, T = struct.unpack_from("<HH", b, (q * M + i) * 4)
        X, Y = 162 + y / 12 * 16, 91 - x / 12 * 16
        fr = B / max(1, B + T)
        if j and not int(r["tissue"]):
            objs.append(f'<circle cx="{X}" cy="{Y}" r="1.1" fill="#8192aa"/>')
            continue
        color = (
            "#223649"
            if B < 50
            else "#b694f7"
            if fr >= 0.70
            else "#6e5c92"
            if fr >= 0.5
            else "#34878e"
        )
        stroke = "#f0eaff" if fr >= 0.7 and B >= 50 else "none"
        objs.append(
            f'<rect x="{X - 7.25}" y="{Y - 7.25}" width="14.5" height="14.5" rx="1.5" fill="{color}" stroke="{stroke}" stroke-width=".8"/>'
        )
    return f"""<div class="fig"><span>{["1,795", "1,269"][j]}개 관측점</span><b>{["피막 안 전체", "실질 안으로 제한"][j]}</b><svg viewBox="0 0 324 203">{"".join(objs)}<circle cx="162" cy="27" r="10.5" fill="none" stroke="#ffbd5b" stroke-width="2.6"/>
    <path d="M10 164h48" stroke="#adc7d9" stroke-width="1.6"/><text x="10" y="178" fill="#c3d5de" font-size="10">36 µm</text></svg>
    <div class="cap"><span>3D 밀집 영역　{1 + j}곳</span><span>FDC 동반 쌍　{j}쌍</span></div></div>"""


def plot():
    seq = [x for x in n302["series"] if 320 <= x["t"] <= 360]
    s = '<svg viewBox="0 0 678 164" id="graph">'
    X = lambda t: 47 + 15 * (t - 320)
    Y = lambda v: 132 - 575 * (v - 0.55)
    for v in [0.55, 0.6, 0.65, 0.7, 0.75]:
        ink = "#8a6aab" if v == 0.7 else "#dbe5e7"
        s += f'<path d="M47 {Y(v)}H647" stroke="{ink}" stroke-dasharray="4 3"/><text x="8" y="{Y(v) + 4}" font-size="11" fill="#617589">{v:.0%}</text>'
    for t in [320, 330, 340, 350, 360]:
        s += f'<text x="{X(t) - 13}" y="154" font-size="11" fill="#5a717c">{t}분</text>'
    for j, ink in enumerate(["#c0701f", "#13837c"]):
        path = " ".join(f"{X(x['t'])},{Y(x['saddle'][j])}" for x in seq)
        s += f'<polyline points="{path}" stroke="{ink}" fill="none" stroke-width="2" stroke-linejoin="round"/>'
        for q in seq:
            value = q["saddle"][j]
            s += f'<circle cx="{X(q["t"])}" cy="{Y(value)}" r="{2.6 if value >= 0.7 else 1.4}" fill="{ink}"/>'
    return s + "</svg>"


doc = (
    """<!doctype html><html lang="ko"><meta charset="utf-8"><title>림프절 모형의 소포 경계와 시드 교차 실험</title><style>"""
    + Path("study/print.css").read_text()
    + "</style><body>"
)
doc += pg(
    1,
    "01　/　핵심 관찰",
    "302의 두 소포 후보는 왜 하나로 보였나",
    "기존 판정에서 두 후보의 연속 유지 시간은 301이 210분, 302가 10분이었다. 같은 궤적을 림프구가 접근할 수 있는 실질에서 다시 읽으면 210분과 180분이다. 두 고밀도 중심은 302에도 남아 있었다.",
    f"""<div class="figs">{sliced(0)}{sliced(1)}</div>
<figcaption>원본 302의 340분, 기준 좌표 Z = 36 µm. 가로가 Y축이고 세로가 X축이다. 밝은 보라색은 B세포가 50개 이상이면서 B/(B+T)가 70% 이상인 관측점이다. 원으로 표시한 곳이 두 중심을 잇는 경로에 있다. 영역 수는 3D 전체에서 계산했다.</figcaption>
<h2>한 지점이 판정을 바꿨다</h2>
<p>피막하동의 관측점 (48, 0, 36) µm에서 반경 32 µm 안에 B세포 77개, T세포 27개가 들어갔다. 이 점은 해당 모형에서 림프구 중심이 갈 수 없는 곳이지만 주변 실질의 세포를 집계했다. 전체 판정에서 이 점 하나만 빼도 그 시점에 두 영역이 분리됐다.</p>
<div class="box"><b>같은 위치의 301</b>　B세포 57개와 T세포 57개로 B세포 비율은 50.0%였다. 302는 74.0%였다. 관측 영역을 제한한 뒤에도 302에는 두 중심 사이에 B세포 비율이 높은 경로가 더 뚜렷했다.</div>
<h2>같은 관측점 주변의 초기 배치와 기질 상태</h2>
{table("시드|초기 B / T|초기 섬유 수|340분 B / T|340분 LT 대리값|340분 FDC 상태", [[301, "22 / 36", 8, "57 / 57", "0.494", "0.441"], [302, "28 / 27", 1, "77 / 27", "0.867", "0.780"]], "tight")}
<p class="foot">반경 32 µm 구를 지나는 섬유를 세었다. 두 구에 기질세포가 각각 한 개씩 있고 FDC 상태 0.5부터 FDC 유사 세포로 센다. 연결을 발견한 뒤 선택한 위치이므로 섬유 한 개가 연결을 만들었다고 단정할 수 없다.</p>
<h2>무엇이 결과를 바꿨나</h2>
<p>초기 FRC 망, 다른 세포의 초기 위치, 운동 난수를 독립적으로 교차한 8개 조합에서 실질 기준으로 7개가 120분 이상 유지됐다. 같은 배치와 운동에서 FRC 망을 301에서 302로 바꾸면 연속 시간이 네 쌍 모두 짧아졌다. 평균 차이는 57.5분이었다.</p>
<p class="foot">실질 관측은 340분의 연결을 본 뒤 추가한 민감도 분석이다. 원래의 전체 관측 결과도 함께 남겼다. 표기한 소포는 FDC 유사 상태를 동반한 모형 내 후보이며, 동물 조직에서 검증된 일차 소포의 발생률을 뜻하지 않는다.</p>""",
)
doc += pg(
    2,
    "02　/　관측의 민감도",
    "공간적 연결과 세포 교환을 따로 확인했다",
    "두 중심을 잇는 경로마다 가장 낮은 B세포 비율을 구했다. 이 중 가장 높은 값이 70% 이상이면 두 중심은 기존 판정에서 연결된다.",
    f"""<h2>시드 302의 1분 간격 재관측</h2>
<div class="foot"><b style="color:#b46b21">● 전체 관측</b>　　 <b style="color:#117970">● 실질 관측</b>　　 점선 70%　·　가장 큰 두 75% 영역이 존재하는 구간</div>
{plot()}
<p>320–360분의 41개 시점에서 전체 영역이 하나로 이어진 경우는 13회였다. 실질에서는 41회 모두 두 FDC 동반 후보가 보였고, 75%에서 전체 관측의 고밀도 영역 수도 줄곧 두 곳이었다. 10분 간격의 추적에서는 330분까지 이어진 110분이 340분에 끊기고 350분부터 다시 시작했다.</p>
<h2>6시간에 끝나는 연속 시간 <small>　단위 분</small></h2>
{table("원본 시드|관측 범위|B 비율 65%|70%|75%|7시간의 70%", [[n, "전체" if v == "all" else "실질", *[heat(minutes(native(n), v, k)) for k in [65, 70, 75]], {(301, "all"): 270, (301, "tissue"): 270, (302, "all"): 0, (302, "tissue"): 240}[n, v]] for n in ids for v in ["all", "tissue"]])}
<p class="foot">7시간은 두 원본만 연장했다. 0분은 두 후보가 그 시점에 새로 검출된 경우도 포함한다. 10분 간격에서 연속 13회 이상일 때 120분 기준을 통과한다. 1분 기록은 보조 관측으로만 썼다.</p>
<div class="row"><div class="box"><b>관측 반경</b><br>실질에서 반경을 28·32·36 µm로 바꾸면 301은 모두 210분, 302는 10·180·180분이다. B세포 최소 수는 구 체적에 맞춰 조정했다.</div>
<div class="box"><b>세포 ID 추적</b><br>300분의 두 중심에 고정한 32 µm 구를 420분까지 10분마다 검사했다. 한쪽에 들어갔다가 반대편에 나타난 B세포는 두 원본 모두 0개였다.</div></div>
<p class="foot">고정 구의 중심 간 거리는 301에서 156.3 µm, 302에서 135.7 µm였다. 경계에서의 교환, 짧은 왕복 또는 같은 클론의 이동은 이 검사로 배제할 수 없다.</p>""",
)


# Step 3. Paired factorial contrasts with common cell and traffic seeds.
def tval(f, p, m, v="tissue"):
    return minutes(one(f, p, m), v)


def frow(p, m):
    whole = [tval(f, p, m, "all") for f in ids]
    tis = [tval(f, p, m) for f in ids]
    return [
        p,
        m,
        *[heat(i) for i in whole + tis],
        f"{tis[1] - tis[0]:+d}" if min(tis) >= 0 else "–",
    ]


follow = "연장 관찰은 매 조합을 대상으로 한 검정과 분리했다."
if Path("study/results/extension.csv").exists():
    ext = [
        q
        for q in tablefile("extension")
        if q["t"] == "420" and q["view"] == "tissue" and q["cut"] == "70"
    ]
    d = {q["step_min"]: q["minutes"] for q in ext}
    follow = f"이 조합만 사후 연장하자 실질에서 370분에 기준을 통과했다. 420분의 10분 간격 판정은 {d['10']}분, 210분부터 1분마다 추적한 판정은 {d['1']}분이었다."
doc += pg(
    3,
    "03　/　세 가지 시드의 독립 교차",
    "초기 FRC 망을 바꾼 효과가 가장 컸다",
    "FRC 위치와 연결을 F, 나머지 세포의 배치를 P, 지속성 운동과 열운동을 M으로 구분했다. 같은 P와 M에서 F만 302로 바꾼 결과를 한 행에 표시했다.",
    f"""<h2>각 조건에서 360분에 끝나는 연속 시간 <small>　단위 분</small></h2>
{
        table(
            "배치 P|운동 M|전체 F301|전체 F302|실질 F301|실질 F302|실질 차이",
            [frow(p, m) for m in [301, 302, 303] for p in ids],
        )
    }
<p class="foot">실질 차이는 F302에서 F301을 뺀 값이다. 초록색은 120분 이상이다. 아래 두 행의 별도 점검에서도 302가 더 짧았다. 운동 303은 아래의 평균 효과에 넣지 않았다.</p>
<h2>초기 8개 조합에서의 평균 변화</h2>
{
        table(
            "302로 바꾼 변수|전체 시간 차이|실질 시간 차이|실질의 연결 경로 비율 차이",
            [
                ["FRC 망 F", "−140분", "−57.5분", "+13.1%p"],
                ["세포 배치 P", "−35분", "+2.5분", "+12.6%p"],
                ["운동 M", "−60분", "−2.5분", "+2.8%p"],
            ],
        )
    }
<p class="foot">연결 경로 비율은 4–6시간에 두 75% 중심이 있는 시점의 경로 최저 비율 최댓값을 실행마다 평균했다. 각 조합이 1회이므로 통계적 유의성이나 모집단에 대한 추정은 제공하지 않는다.</p>
<p style="margin-top:12px">실질에서 P를 302로 바꾼 효과는 F301에서는 +20분과 +30분, F302에서는 −40분과 0분이었다. 평균이 작아도 배치 효과는 망과 운동에 따라 달랐다. 원본의 운동만 맞바꿔도 실질 기준 301은 210분에서 180분으로, 302는 180분에서 150분으로 줄었다.</p>
<div class="box"><b>110분에서 끝난 조합</b>　F302·P302·M301의 240분에 두 영역이 있었지만 한쪽 내부 B세포 비율이 68.8%였다. 250분에는 73.2%로 올라 쌍이 다시 추적됐다. {
        follow
    }</div>
<h2>무엇을 같게 유지했나</h2>
<p>교차 실험은 세포 4,653개, FRC 123개, 섬유 492개, 크기와 출입 난수의 시드 301을 공유한다. 두 기질 위치 중 어느 한쪽과 겹치는 세포는 P에 따라 95개 또는 98개를 가까운 빈자리로 옮겼다. 망, 배치, 운동 상태는 별도 해시로 확인했다.</p>
<p class="foot">원본은 크기·출입·세포 수까지 달랐다. 같은 세 숫자의 교차 실행과 원본은 서로 다른 초기 조건이다. 유입구와 장기 형상은 고정했고, 소포의 위치와 개수는 입력하지 않았다.</p>""",
)


# Distinguish centre location from apparent connectivity of the rim.
def alignment_panel(t):
    import struct

    keys = [one(f, p, m) for f in ids for p in ids for m in ids]
    all_maps = []
    for key in keys:
        b = gzip.decompress(Path("study/assets/" + key + ".bin.gz").read_bytes())
        ix = t // 10
        all_maps.append(
            list(
                struct.iter_unpack(
                    "<HH", b[ix * len(probes) * 4 : (ix + 1) * len(probes) * 4]
                )
            )
        )
    pixels = []
    for i, loc in enumerate(probes):
        if float(loc["z"]) != 0:
            continue
        x, y = [float(loc[k]) for k in "xy"]
        X = 106 + y / 12 * 10.8
        Y = 78 - x / 12 * 10.8
        if not int(loc["tissue"]):
            pixels.append(f'<circle cx="{X}" cy="{Y}" r="1" fill="#667c95"/>')
            continue
        ratios = [m[i][0] / sum(m[i]) for m in all_maps if sum(m[i]) > 0]
        frac = sum(ratios) / len(ratios) if ratios else 0.5
        start, end, v = (
            ([64, 207, 196], [49, 64, 87], 2 * frac)
            if frac <= 0.5
            else ([49, 64, 87], [192, 146, 245], 2 * frac - 1)
        )
        color = (
            "rgb("
            + ",".join(str(round(u + (w - u) * v)) for u, w in zip(start, end))
            + ")"
        )
        pixels.append(
            f'<rect x="{X - 5}" y="{Y - 5}" width="10" height="10" rx="1" fill="{color}"/>'
        )
    return (
        f'<div><b>{t}분</b><svg viewBox="-10 -1 232 167">{"".join(pixels)}</svg></div>'
    )


def correlations():
    import statistics as st

    m = tablefile("map-agreement")
    seq = []
    for t in range(0, 361, 10):
        c = [
            float(r["pearson"])
            for r in m
            if int(r["t"]) == t and r["includes303"] == "0" and "P" in r["changed"]
        ]
        seq.append((t, min(c), st.median(c), max(c)))
    x = lambda t: 45 + t * 1.62
    y = lambda c: 147 - c * 127
    lines = ""
    for r in [0, 0.25, 0.5, 0.75, 1]:
        lines += f'<text x="5" y="{y(r) + 4}" font-size="11" fill="#436679">{r:.2f}</text><path stroke="#d5e2e2" d="M45 {y(r)}H628"/>'
    line = lambda j, pts: " ".join(f"{x(a[0])},{y(a[j])}" for a in pts)
    lines += f'<polygon points="{line(1, seq)} {line(3, reversed(seq))}" fill="#d1eeea"/><polyline points="{line(2, seq)}" stroke="#15827b" stroke-width="2.5" fill="none"/>'
    for t in [0, 60, 120, 180, 240, 300, 360]:
        lines += (
            f'<text x="{x(t) - 12}" y="165" font-size="11" fill="#436679">{t}분</text>'
        )
        if t in [0, 60, 180, 360]:
            v = seq[t // 10][2]
            lines += f'<circle r="3.5" cx="{x(t)}" cy="{y(v)}" fill="#0a7870"/><text x="{x(t) + 6}" y="{y(v) - 8}" font-size="11" font-weight="bold" fill="#105857">{v:.3f}</text>'
    return '<svg viewBox="0 0 678 174" style="width:100%">' + lines + "</svg>"


doc += pg(
    4,
    "04　/　위치와 경계의 구분",
    "초기 배치가 달라도 두 중심은 장축을 따라 정렬됐다",
    "소포 위치를 입력하지 않은 여덟 조합에서 6시간의 두 고밀도 중심을 잇는 선은 모두 장축과 5° 이내로 정렬됐다. 공통된 장기 구조와 유입 경로가 위치에 주는 영향을 고려해야 한다.",
    f"""<div class="slices">{"".join(alignment_panel(t) for t in [0, 60, 360])}</div>
<div class="scale4"><b>T세포 우세</b><div></div><b>B세포 우세</b></div>
<figcaption>Z = 0 µm에서 실질 관측점의 B/(B+T)를 8개 조합에 걸쳐 같은 가중치로 평균했다. 가로가 장축 Y다. 회색 점은 실질 집계에서 제외했다. 70% 문턱이나 최소 B세포 수를 적용하지 않은 그림이다.</figcaption>
<h2>배치가 다른 실행 사이의 공간 상관</h2>
{correlations()}
<figcaption>같은 실질 관측점에서 B/(B+T)를 비교한 피어슨 상관계수. P301을 쓴 네 실행과 P302를 쓴 네 실행을 조합한 16쌍이다. 실선은 중앙값, 옅은 띠는 최솟값과 최댓값이다. 신뢰구간을 표시하지 않았다.</figcaption>
<p style="margin-top:12px">다른 배치로 시작한 두 지도의 공간 상관은 0분에 0.046이었다. 6시간에는 0.927–0.991이 됐다. 전체 분리 패턴이 뚜렷해지면서 상관이 높아져도 국소 차이는 남는다. 관측점별 절대 차이의 평균은 16쌍의 중앙값 기준으로 4.0%p에서 6.2%p로 늘었다.</p>
<div class="box"><b>위치는 비슷하고 경계의 민감도는 달랐다.</b>　6시간의 실질에서 75% 기준으로 검출된 두 큰 영역의 중심 간 거리는 142.7–147.8 µm였고 장축과 이룬 각은 1.8–4.7°였다. 밀집 영역의 기하학적 중심을 사용했다. FDC 동반 및 연속 유지 여부는 별도로 평가했다.</div>
<h2>위치를 제약한 요소를 구분하려면</h2>
<p>모든 실행에 같은 장기 형상, 양쪽 HEV 분지, 유출로와 유입 규칙을 썼다. 이 구조의 공간적 영향과 세포의 자기조직화를 분리하려면 측정된 서로 다른 혈관·림프관 기하에서도 망과 배치를 반복 교차해야 한다.</p>
<p class="foot">두 중심을 찾은 뒤에만 장축과의 각도를 계산했다. 상관과 각도는 사후 기술량이다. 반복에 같은 P가 쓰이고 인접한 구도 겹치므로 16쌍이나 1,269개 관측점을 독립 표본으로 취급하지 않았다.</p>""",
)

# Step 4. Physical and biological controls.
conditions = [
    ("base", "기본"),
    ("staticFlow", "압력 차 0"),
    ("weakFeedback", "기질 피드백 0.75배"),
    ("locked", "기질·피막 고정"),
    ("noTaxis", "화학주성 0"),
    ("rewire301", "연결 교환 301"),
    ("rewire302", "연결 교환 302"),
]


def controlrow(c, label):
    keys = [one(f, 301, 301, c) for f in ids]

    def read(k, field):
        a = lookup.get((k, "tissue", 70))
        return a[field] if a else "–"

    return [
        label,
        *[heat(minutes(key, v)) for v in ["all", "tissue"] for key in keys],
        *[read(k, "nPairs4to6h") for k in keys],
    ]


def pairtext(c):
    return "·".join(heat(minutes(one(f, 301, 301, c)))[1] for f in ids)


doc += pg(
    5,
    "05　/　물리·생물학적 대조",
    "유동과 기질 신호에 대한 반응은 망에 따라 달랐다",
    "배치와 운동을 모두 301로 고정하고 한 번에 한 조건씩 바꿨다. 두 후보가 자주 보이는 경우에도 중간에 한 번이라도 추적이 끊기면 마지막 연속 시간은 짧아진다.",
    f"""<h2>360분에 끝나는 연속 시간과 4–6시간의 쌍 관측 횟수</h2>
{table("변경한 조건|전체 301|전체 302|실질 301|실질 302|횟수 301|횟수 302", [controlrow(*q) for q in conditions], "tight")}
<p class="foot">301·302는 FRC 망이다. 가운데 네 열은 분이며 마지막 두 열은 실질에서 4–6시간의 13개 시점 중 적어도 한 쌍이 검출된 횟수다. 상단 기본 조건 두 개는 3쪽의 첫 행과 같다.</p>
<h2>유체와 신호를 해석하는 기준</h2>
<p><strong>압력 차</strong>　15 mPa에서 0으로 낮추자 302에서 실질의 쌍 관측이 13회에서 2회로 줄었다. 6시간의 FDC 유사 세포 수는 57개에서 71개로 늘었다. 압력 구동 흡수, 이류, 세포의 유체 동반 이동이 함께 바뀌며 확산은 계속된다.</p>
<p><strong>기질 피드백</strong>　국소 LT·TNF 생성 대리식을 0.75배로 줄인 302는 13회 중 10회에 쌍이 보였다. 최장 연속 시간은 80분이었다. 특정 수용체 활성을 25% 억제했다는 의미는 없다.</p>
<p><strong>화학주성과 역학</strong>　화학주성 방향 항을 모두 끄면 실질 연속 시간은 301·302 순서로 {pairtext("noTaxis")}분이었다. 기질과 피막의 변형을 함께 멈추면 {pairtext("locked")}분이었다. 각 리간드나 피막만의 효과로 해석할 수 없다. 두 망에서 방향 항을 끈 경우 6시간 동안 쌍이 한 번도 검출되지 않았다.</p>
<h2>FRC 위치를 보존하고 연결만 일부 변경</h2>
<p>두 망의 평균 차수는 모두 8이다. F301·F302의 평균 최단 경로는 각각 4.22개와 3.83개의 섬유를 지나고, Y = 0을 가로지르는 섬유는 29개와 38개였다. 기본 교차 8개에서 F302는 6시간 B/(B+T)이 평균 3.0%p 낮았지만 두 중심을 잇는 경로의 B세포 비율은 4–6시간에 13.1%p 높았다.</p>
<div class="box"><b>연결 교환의 범위</b>　정점 위치, 각 차수와 최소 신장 트리를 유지하고 492개 중 48개의 연결을 바꿨다. 두 교환에서 실질 연속 시간은 각각 {pairtext("rewire301")}분과 {pairtext("rewire302")}분이었다. 총길이도 약 2% 늘어났으므로 특정 연결의 효과를 따로 추정할 수 없다.</div>""",
)
# Step 5. Interpretation, evidence and caveats.
topics = [
    (
        "관측 범위",
        "Takeda 등, 2023<br>Trends Immunol. 그림 1",
        "피막하동 천장·바닥과 실질을 조직 영상에서 먼저 분할하고, 독립적인 연속 절편에서 판정을 반복한다. 단면 한 장에 보이는 두 덩어리가 3D에서 분리됐는지도 확인한다.",
    ),
    (
        "기질의 장력",
        "Horsnell 등, 2022<br>Assen 등, 2022<br>Nat. Immunol.",
        "정상 조직의 기질 장력과 자극 뒤의 팽창은 시간 규모가 다르다. TRC·도관과 B세포 쪽 기질의 변형 차이를 세포 상태별 물성으로 시험하고 피막의 지연 반응과 분리한다.",
    ),
    (
        "유체와 리간드",
        "Jafarnejad 등, 2015·2017<br>Lymphat. Res. Biol.<br>J. Immunol.",
        "CCL19, 자유형·결합형 CCL21, ACKR4의 위치에 따라 기울기가 달라진다. 혈관 표면적과 교질삼투압이 흡수에 주는 영향을 따로 측정해야 한다.",
    ),
    (
        "세포의 이동",
        "Chen 등, 2026<br>Nat. Immunol. 그림 1",
        "경계의 밀도와 세포 교환을 구분했다. 면역 자극 뒤 배중심에서 측정한 S1PR2–Gα13 의존적 구획화를 미경험 B세포의 경계력으로 적용하지 않았다.",
    ),
    (
        "림프관 되먹임",
        "Kataru 등, 2011<br>Shin 등, 2015<br>Park 등, 2017 온라인",
        "T세포·IFN-γ와 림프관 형성의 관계는 활성 상태와 관찰 기간에 맞춰 해석한다. TH2·TH17 관련 결과를 무항원 조건의 기본 분비율로 두지 않았다.",
    ),
]


def topic(t, ref, desc):
    return f'<div class="topic"><div><b>{t}</b><small>{ref}</small></div><div>{desc}</div></div>'


doc += pg(
    6,
    "06　/　문헌과 검증의 범위",
    "생체에서 검증할 경계와 기전",
    "첨부 논문 19편을 다시 확인했다. 이번 계산에서는 기존 모형의 해부학과 신호식을 유지하고 관측 영역, 개별 세포 이동, FRC 연결 교환을 추가로 점검했다.",
    f"""<div style="margin-top:20px">{"".join(topic(*s) for s in topics)}</div>
<h2>결과를 어디까지 해석할 수 있나</h2>
<p>두 원본과 운동 교환 2개, 기본 교차 8개 모두에서 6시간의 좌표와 B·T 총수를 고정하고 표지만 199번씩 섞었다. 무작위 표지에서는 70% 기준으로 14점 이상 연결된 영역이 한 번도 나오지 않았다. 이 검사는 한 시점에서의 분리를 뒷받침한다.</p>
<p>같은 B·T 유입구를 공유해도 초기 보행 가중치와 물리적 접근성에는 차이가 있다. 고정된 혈관과 피막, 두 종류의 망만으로 마우스 림프절의 소포 수나 정상 발생률을 정할 수 없다. 세포 크기가 유한한데도 모형 입자 사이에는 부분적 겹침이 허용된다.</p>
<div class="box warning"><b>검증이 필요한 가정</b>　기본 교차군의 6시간 체적은 모두 초기값의 약 97%로 하한에 닿았다. 같은 스프링 물성, 단순화한 혈관 흡수, 결정론적 농도장, 저차원 FDC 신호가 결과에 미친 영향을 더 분리해야 한다. 이번 실험은 전 키놈의 원자 수준 분자동역학이나 장기 생체 검증을 포함하지 않는다.</div>
<p class="foot">패키지의 SEEDS.md에 재현 절차와 자료 형식을, study/PAPERS.md에 논문별 DOI, 페이지, 모형에 반영한 부분과 남은 쟁점을 정리했다. 모든 시간은 모형 시간이다.</p>""",
)
doc += "</body></html>"
target = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("Lymphverve-Seeds-Report.pdf")
with sync_playwright() as pw:
    browser = pw.chromium.launch(
        executable_path=shutil.which("chromium"),
        args=["--no-sandbox", "--disable-dev-shm-usage"],
    )
    p = browser.new_page()
    p.context.set_offline(True)
    p.set_content(doc)
    p.emulate_media(media="print")
    p.evaluate("document.fonts.ready")
    gaps = p.eval_on_selector_all(
        "section",
        """els=>els.map(el=>Math.round(el.querySelector('footer').getBoundingClientRect().top-el.querySelector('.content').getBoundingClientRect().bottom))""",
    )
    print("Space above footers", gaps, flush=True)
    p.pdf(path=str(target), prefer_css_page_size=True, print_background=True)
    browser.close()
    assert min(gaps) > 8, "Report overflow"
