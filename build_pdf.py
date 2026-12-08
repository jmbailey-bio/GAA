"""Typeset the local GAA (Pompe disease) manuscript with headless Chrome using STIX Two Text lining numerals and exact 14.25 pt leading."""

import base64
from io import BytesIO
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import markdown
import pymupdf
from fontTools import subset
from fontTools.pens.boundsPen import BoundsPen
from fontTools.pens.transformPen import TransformPen
from fontTools.pens.ttGlyphPen import TTGlyphPen
from fontTools.ttLib import TTFont
from fontTools.varLib.instancer import instantiateVariableFont
from matplotlib import font_manager

ROOT = Path(__file__).resolve().parent
STEM = "GAA_Translational_Pharmacology_Preprint"
TITLE = "Pompe disease (GAA): functional genomics, C-branched iminosugar SASA, and +1 selectivity-shelf vector design"
SUBJECT = "Pompe disease (GAA) translational pharmacology: 4-cohort human functional genomics audit, 960-point biological-assembly SASA across 13 structures, and dual-pH C-branched iminosugar vector design"
CSS = """
@page {
  size: letter; margin: 0.5625in 0.6875in 0.59375in;
  @bottom-left { content: "BAILEY   /   GAA TRANSLATIONAL PHARMACOLOGY"; font: 7pt Arial; color: #586c73; }
  @bottom-right { content: counter(page); font: 8pt Arial; color: #586c73; }
}
* {box-sizing: border-box}
html {font-family: "STIX Two Text", "STIX Two Math", serif; font-size: 10.2pt; line-height: 14.25pt; color: #172c35; font-variant-numeric: lining-nums; font-feature-settings: "lnum" 1}
body {margin: 0}
h1,h2,h3,.byline,.meta,th {font-family: Arial, sans-serif}
h1 {font-size: 19.2pt; line-height: 1.13; letter-spacing: -.32pt; color:#103a42; margin: 4pt 0 9pt}
h2 {font-size: 14.2pt; line-height:1.16; margin: 11pt 0 6pt; color: #154950}
h2,h3 {break-after: avoid; page-break-after: avoid}
h3 + p, .table-note {break-after: avoid; page-break-after: avoid}
.table-note {margin: 2pt 0 5pt; font: 8.8pt/1.32 Arial, sans-serif; color: #425b64}
h3 {font-size: 11pt; margin:10pt 0 3pt; color:#19565b}
p {margin:4.5pt 0 6.5pt; orphans: 2; widows: 2}
ul {padding-left: 16pt; margin: 4pt 0 7pt}
ul li {margin: 0 0 3.5pt; break-inside: avoid}
hr {border: none; border-top: 1px solid #d4e0e2; margin: 7pt 0 9pt}
.byline {font-size: 11.4pt; font-weight: bold; margin:0}
.meta {font-size: 8.8pt; line-height:1.45; color:#52656e; margin:3pt 0 11pt}
a {color:#105c67; text-decoration:none; hyphens: none}
table {border-collapse:collapse; width:100%; margin:5.5pt 0; font: 7.9pt/1.22 Arial,sans-serif}
.keep-table {break-inside: avoid; page-break-inside: avoid}
thead {display:table-header-group}
tr {break-inside:avoid; page-break-inside:avoid}
th {text-align:left; color:#164c52; background:#e6efed; border-bottom:1px solid #70a098}
td, th {padding:2.5pt 3.9pt; vertical-align:top}
td {border-bottom:.5pt solid #dae2e4}
figure {margin:7pt 0 6pt; break-inside:avoid}
figure img {display:block;width:100%;height:auto}
figure.chemistry img {width:100%;margin:0 auto}
figcaption {font:8.7pt/1.30 Arial,sans-serif; color:#425b64; margin:3.5pt 0}
code {font-size:8pt;hyphens: none; white-space: nowrap}
.nowrap,.short-bold,sup,sub {white-space: nowrap}
sup,sub {line-height: 0}
ol {padding-left: 18pt; margin:4pt 0; font-size:9.0pt; line-height:1.30}
ol li {margin:0 0 1.4pt; break-inside:avoid}
"""


def print_fonts(source):
    """Preserve STIX text and digit widths, aligning each numeral's ink to baseline/cap height."""
    faces = []
    for style in ("normal", "italic"):
        for weight in (400, 700):
            prop = font_manager.FontProperties(family="STIX Two Text", style=style)
            # The variable TrueType face advertises its default weight.
            path = font_manager.findfont(prop, fallback_to_default=False)
            font = TTFont(path)
            if "fvar" in font:
                font = instantiateVariableFont(font, {"wght": weight}, inplace=True)
            elif weight != 400:
                prop.set_weight(weight)
                font = TTFont(font_manager.findfont(prop, fallback_to_default=False))
            subsetter = subset.Subsetter()
            subsetter.populate(text=source + "0123456789−×→")
            subsetter.subset(font)
            glyphs = font.getGlyphSet()
            cap = font["OS/2"].sCapHeight
            for digit in "0123456789":
                name = font.getBestCmap()[ord(digit)]
                bounds = BoundsPen(glyphs)
                glyphs[name].draw(bounds)
                _, bottom, _, top = bounds.bounds
                scale = cap / (top - bottom)
                pen = TTGlyphPen(glyphs)
                glyphs[name].draw(TransformPen(pen, (1, 0, 0, scale, 0, -bottom * scale)))
                font["glyf"][name] = pen.glyph()
            # Rename the embedded derivative and preserve upstream attribution.
            suffix = ("Bold" if weight == 700 else "Regular") + ("Italic" if style == "italic" else "")
            for record in font["name"].names:
                if record.nameID in (1, 2, 3, 4, 6, 16, 17):
                    name = {1: "Pompe Print Serif", 2: suffix, 3: "PompePrintSerif-" + suffix,
                            4: "Pompe Print Serif " + suffix, 6: "PompePrintSerif-" + suffix,
                            16: "Pompe Print Serif", 17: suffix}[record.nameID]
                    record.string = name.encode(record.getEncoding())
            stream = BytesIO()
            font.save(stream)
            data = base64.b64encode(stream.getvalue()).decode("ascii")
            faces.append(f'@font-face {{font-family:"STIX Two Text"; font-style:{style}; '
                         f'font-weight:{weight}; src:url(data:font/ttf;base64,{data}) format("truetype");}}')
    return "\n".join(faces)


def embed(match):
    name = match[1]
    path = (ROOT / name).resolve()
    if ROOT not in path.parents or not path.is_file():
        raise ValueError(name)
    encoded = base64.b64encode(path.read_bytes()).decode()
    return f'src="data:image/png;base64,{encoded}"'


_SUP_TRANS = str.maketrans("⁻⁰¹²³⁴⁵⁶⁷⁸⁹", "−0123456789")
_MONTHS = (
    r"(?:January|February|March|April|May|June|July|August|September|October|November|December"
    r"|Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)"
)
_NOWRAP_RE = re.compile(
    r"(?:"
    r"[+−-]?\d+(?:\.\d+)?\s*±\s*\d+(?:\.\d+)?(?:\s*(?:m|pp|Å²?|percentage points|%))?"
    r"|"
    r"\b(?:MW\s+p|paired\s+[pq]|Welch\s+[pq]|[pq](?:_panel|_full)?|ρ|r)\s*(?:&lt;|&gt;|[=<>≤≥])\s*[+−-]?\d+(?:\.\d+)?(?:[–-]\d+(?:\.\d+)?|\s*×\s*10[⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)?"
    r"|[+−-]?\d+(?:\.\d+)?\s*×\s*10[⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+"
    r"|\b\d+/\d+\s*=\s*\d+(?:\.\d+)?%"
    r"|\b(?:m_panel|[Nnm])\s*=\s*\d+(?:,\d+)*(?:\s+vs\s+\d+(?:,\d+)*)?"
    r"|\bq_panel\s+[+−-]?\d+(?:\.\d+)?(?:\s*×\s*10[⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)?"
    r"|\blog₂\(count \+ 1\)"
    r"|[+−-]?\d+(?:\.\d+)?\s*→\s*[+−-]?\d+(?:\.\d+)?"
    r"|\b\d+(?:,\d+)*-(?:residue|aa)\b"
    r"|\b\d+-(?:mo|wk|yr|d)\b"
    r"|\b\d{1,2}\s+" + _MONTHS + r"(?:\s+\d{4})?\b"
    r"|\b" + _MONTHS + r"\s+\d{4}\b"
    r"|\b(?:TPSA|MW|cLogP|charge|HBD|HBA)\s+[+−-]?\d+(?:\.\d+)?(?:[–-]\d+(?:\.\d+)?)?\s+vs\s+[+−-]?\d+(?:\.\d+)?(?:[–-]\d+(?:\.\d+)?)?(?:\s*Å²)?"
    r"|\b(?:TPSA|MW|cLogP|charge|HBD|HBA)\s+[+−-]?\d+(?:\.\d+)?(?:[–-]\d+(?:\.\d+)?)?(?:\s*Å²)?"
    r"|(?:ΔSASA|Δ)\s*(?:&lt;|&gt;|[≤≥<>])\s*[+−-]?\d+(?:\.\d+)?(?:\s*Å²)?"
    r"|(?:\bat\s+)?(?:&lt;|&gt;|[≤≥<>])\s*[+−-]?\d+(?:,\d+)*(?:\.\d+)?(?:\s*(?:mg/kg/day|mg/kg|mg/day|mg|µmol/L|nM|mM|µM|Å²?|%|days|weeks|wk|months|mo|years|yr|h))?"
    r"|(?:\bdelta|ΔSASA|Δ)\s*[+−-]?\d+(?:\.\d+)?(?:\s*Å²)?"
    r"|(?<![\w.])[+−-]?\d+(?:,\d+)*(?:\.\d+)?%?\s+vs\s+[+−-]?\d+(?:,\d+)*(?:\.\d+)?%?(?:\s*(?:Å²?|µmol/L|µM|nM|mM|mg/kg/day|mg/kg|mg|pp))?"
    r"|(?:95% CI\s+)?[+−-]?\d+(?:\.\d+)?(?:\s*[–]\s*|\s+to\s+)[+−-]?\d+(?:\.\d+)?(?:\s*(?:percentage points|Å²?|%|pp|µmol/L|nM|mM|µM|mg/kg/day|mg/kg|mg/day|mg|days|weeks|wk|months|mo|years|yr|log₂))?"
    r"|(?<![\w.])\d+(?:\.\d+)?-fold\b"
    r"|(?<![\w.])[+−-]?\d+(?:,\d+)*(?:\.\d+)?\s*(?:log₂|percentage points|mg/kg/day|mg/kg|mg/day|mg|µmol/L|nM|mM|µM|Å²?|hours|h|days|weeks|wk|months|mo|years|seconds|s|yr|pp|aa|m)\b"
    r"|5-C-[A-Za-z0-9-]+-DNJ|--self-test|GAA_bsa_[123]\b|clinical_precedence|concomitant_or_other"
    r"|\b(?i:3-step|52-week|78-week|97-week|14-day|960-point|160-point|pH-gated|pH-jump|anti-drug|bis-M6P|cross-variant|late-onset|infantile-onset|first-in-human|open-label|double-blind|placebo-controlled|two-sided|one-sided|full-matrix|full-length)\b"
    r"|GAA-OPT-\d+(?:–\d+)?"
    r"|\benableIndirect:\s+false\b"
    r"|\bpH\s+\d+(?:\.\d+)?"
    r"|\b(?:PMID|DOI|PDB|GSE|NCT|Table|Figure)\s+[A-Za-z0-9._/()-]+"
    r"|\b(?:c\.-32-13T&gt;G|c\.-32-13T>G|CI-M6PR|6-MWD|6MWT|rhGAA|anti-rhGAA|C-branched|NB-DNJ|1-DNJ|N-hydroxyethyl-DNJ|1-C-heptyl-LAB|5-C-phenethyl-DNJ|Aliphatic_long_chain|heavy_metal|thiol_2|isolated_alkene|dimorphite-dl|BH-FDR|X-ray|Cα|bis-M6P|ERT-naive|ERT-experienced|Mini-COMET|ACTUS-101|SPK-3006|AT845|MZE001|ATB200/AT2221|Díaz-Manera|Roig-Zamboni|N-terminal|C-terminal|co-crystallized)\b"
    r"|(?<![\w-])[\w]+(?:[-‐][\w]+)+(?![\w-])"
    r")"
)


def _format_sub_sup(text):
    text = re.sub(
        r"(\d+(?:\.\d+)?)\s*×\s*10([⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)",
        lambda m: f"{m.group(1)} × 10<sup>{m.group(2).translate(_SUP_TRANS)}</sup>",
        text,
    )
    text = text.replace("log₂", "log<sub>2</sub>").replace("log₁₀", "log<sub>10</sub>")
    text = re.sub(r"\bq_(panel|full)\b", r"q<sub>\1</sub>", text)
    text = re.sub(r"\bm_panel\b", "m<sub>panel</sub>", text)
    text = text.replace("SO₂", "SO<sub>2</sub>").replace("Me₂", "Me<sub>2</sub>")
    return text


def _wrap_nowrap(match):
    return f'<span class="nowrap">{_format_sub_sup(match.group(0))}</span>'


def build_html():
    md = (ROOT / (STEM + ".md")).read_text(encoding="utf-8")
    rendered = markdown.markdown(md, extensions=["tables", "fenced_code", "sane_lists"])
    rendered = re.sub(r'src="(figures/[^"]+)"', embed, rendered)
    rendered = re.sub(
        r"(<h3>Table [14]\.[^<]*</h3>\s*(?:<p class=\"table-note\">.*?</p>\s*)?<table>.*?</table>)",
        r'<div class="keep-table">\1</div>',
        rendered,
        flags=re.DOTALL,
    )

    bits = re.split(r"(<[^>]*>)", rendered)
    for i in range(0, len(bits), 2):
        bits[i] = re.sub(
            r"(\S+)\s+(\[\d+(?:(?:\s*,\s*|[–\-])\d+)*\][.,;:]?)",
            r'\1&nbsp;<span class="nowrap">\2</span>',
            bits[i],
        )
    rendered = "".join(bits)

    bits = re.split(r"(<[^>]*>)", rendered)
    in_code = False
    for i, chunk in enumerate(bits):
        if i % 2 == 1:
            low = chunk.lower()
            if low.startswith("<code"):
                in_code = True
            elif low.startswith("</code"):
                in_code = False
            continue
        if in_code or not chunk:
            continue
        out = []
        pos = 0
        for m in _NOWRAP_RE.finditer(chunk):
            if m.start() > pos:
                out.append(_format_sub_sup(chunk[pos : m.start()]))
            out.append(_wrap_nowrap(m))
            pos = m.end()
        if pos < len(chunk):
            out.append(_format_sub_sup(chunk[pos:]))
        bits[i] = "".join(out)

    rendered = "".join(bits)
    def protect_short_bold(match):
        inner = match[1]
        visible = re.sub(r"<[^>]+>", "", inner)
        if len(visible) <= 42 and re.search(r"\d", visible):
            return f'<strong class="short-bold">{inner}</strong>'
        return match[0]
    rendered = re.sub(r"<strong>(.*?)</strong>", protect_short_bold, rendered, flags=re.S)
    return (
        '<!doctype html><html><head><meta charset="utf-8"><meta name="author" content="Jacob M. Bailey"><title>'
        + TITLE
        + "</title><style>"
        + print_fonts(md)
        + CSS
        + "</style></head><body>"
        + rendered
        + "</body></html>"
    )


def main():
    doc = build_html()
    chrome = (
        os.environ.get("CHROME_BIN")
        or shutil.which("google-chrome")
        or shutil.which("chromium")
        or "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
    )
    dest = ROOT / (STEM + ".pdf")
    with tempfile.TemporaryDirectory(dir="/tmp", prefix="gaa-print-") as tmp:
        page = Path(tmp) / "preprint.html"
        page.write_text(doc, encoding="utf-8")
        pdf = Path(tmp) / "preprint.pdf"
        subprocess.run(
            [
                chrome,
                "--headless",
                "--disable-gpu",
                "--no-pdf-header-footer",
                "--disable-extensions",
                "--user-data-dir=" + tmp + "/profile",
                "--print-to-pdf=" + str(pdf),
                page.as_uri(),
            ],
            check=True,
            capture_output=True,
            timeout=120,
        )
        if not pdf.exists():
            raise RuntimeError("Chrome did not produce a PDF")
        shutil.copyfile(pdf, dest)

    audit = ROOT / ".cache" / "rendered"
    audit.mkdir(parents=True, exist_ok=True)
    for old in audit.glob("page-*.png"):
        old.unlink()
    with pymupdf.open(dest) as pdf:
        meta = dict(pdf.metadata)
        meta["author"] = "Jacob M. Bailey"
        meta["title"] = TITLE
        meta["subject"] = SUBJECT
        pdf.set_metadata(meta)
        pdf.saveIncr()
        for i, page in enumerate(pdf, 1):
            txt = page.get_text().strip()
            if len(txt) < 60:
                raise ValueError(f"Empty page {i}")
            if "class=" in txt or "<span" in txt:
                raise ValueError(f"Raw HTML leaked onto page {i}")
            page.get_pixmap(dpi=150, alpha=False).save(audit / f"page-{i:02}.png")
        print(f"{len(pdf)} PDF pages rendered at 150 dpi.")


if __name__ == "__main__":
    main()
