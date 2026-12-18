import collections
import copy
import csv
import hashlib
import io
import json
import math
from pathlib import Path

import pdfplumber
from pypdf import PdfReader, PdfWriter
from pypdf.generic import ContentStream
from reportlab.lib.colors import CMYKColor, Color, HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas


ROOT = Path(__file__).resolve().parents[2]
HISTORY = ROOT / '02_virus_taxonomy/Fig1_update_20261210'
ORIGINAL = HISTORY / 'Fig1_before_update.pdf'
CURRENT = ROOT / '02_virus_taxonomy/Fig1.pdf'
SOURCE = ROOT / '06_revised_manuscript_documents/Supplementary_Table6.csv'
TARGET = Path(__file__).resolve().parent / 'Fig1_rebuilt.pdf'
AUDIT = Path(__file__).resolve().parent / 'counts_rebuilt.json'
WIDTH, HEIGHT = 595.276, 841.89

for name, filename in [('Arial', 'Arial.ttf'), ('ArialItalic', 'Arial Italic.ttf'), ('ArialBold', 'Arial Bold.ttf')]:
    pdfmetrics.registerFont(TTFont(name, '/System/Library/Fonts/Supplemental/' + filename))

C_FAMILIES = (
    [('Caldarchaeales', f) for f in ['JAVZCJ01', 'NZ13-MGT', 'HR02', 'Wolframiiraptoraceae', 'Calditenuaceae', 'Caldarchaeaceae', 'Caldiarchaeaceae', '']]
    + [('Geothermarchaeales', 'JDFR-13'), ('Conexivisphaerales', 'UBA164'), ('JACIWG01', 'JACIWG01')]
    + [('Nitrososphaerales', f) for f in ['UBA183', 'CADDZS01', 'JACPRH01', 'JAAOZN01', 'JANXEG01', 'Gagatemarchaeaceae', 'Nitrosocaldaceae', 'Nitrososphaeraceae', 'Nitrosopumilaceae', '']]
)
B_GROUPS = ['Wolframiiraptoraceae', 'Calditenuaceae', 'Caldarchaeaceae', 'Caldiarchaeaceae', 'Cald. undefined families', 'Geotherm. undefined families', 'Conexivis. undefined families', 'JACIWG01 undefined families', 'Gagatemarchaeaceae', 'Nitrosocaldaceae', 'Nitrososphaeraceae', 'Nitrosopumilaceae', 'Nitroso. undefined families', 'Multiple host families']
VIRAL_GROUPS = ['Tokiviricetes', 'Caudoviricetes', 'Belvinaviricetes', 'Thaspi-/Nipumfusi-viridae']
HABITATS = ['Thermal springs', 'Hydrothermal vents', 'Marine', 'Sediment', 'Soil', 'Freshwater', 'Engineered', 'Tissue', 'Digestive system', 'Multiple habitats']


def ranks(lineage):
    out = dict(token.split('__', 1) for token in lineage.split(';') if '__' in token)
    if out.get('o') == 'Caldiarchaeales':
        out['o'] = 'Caldarchaeales'
    return out


def assigned_families(members):
    raw = {(r.get('o', ''), r.get('f', '')) for m in members for lin in m['Host Lineage'].split(',') for r in [ranks(lin)]}
    named = {(o, f) for o, f in raw if f}
    named_orders = {o for o, f in named}
    # Preserve all explicit families, and avoid counting ancestor-only labels
    # again when a more resolved assignment is available for that vOTU.
    return {pair for pair in raw if pair[1] or (pair[0] and pair[0] not in named_orders) or (not pair[0] and not named)}


def display_group(family):
    order, name = family
    if order == 'Caldarchaeales':
        return name if name in B_GROUPS[:4] else 'Cald. undefined families'
    if order == 'Nitrososphaerales':
        return name if name in B_GROUPS[8:12] else 'Nitroso. undefined families'
    return {'Geothermarchaeales': 'Geotherm. undefined families', 'Conexivisphaerales': 'Conexivis. undefined families', 'JACIWG01': 'JACIWG01 undefined families'}[order]


with SOURCE.open(encoding='utf-8-sig') as handle:
    records = list(csv.DictReader(handle))
grouped = collections.defaultdict(list)
for record in records:
    grouped[record['vOTU'].removesuffix('*')].append(record)
assert len(records) == 352 and len(grouped) == 212

family_counts, family_new = collections.Counter(), collections.Counter()
left_counts, middle_counts, right_counts = collections.Counter(), collections.Counter(), collections.Counter()
left_links, right_links = collections.Counter(), collections.Counter()
included, excluded, omitted_assignments = [], [], []
for vid, members in grouped.items():
    raw = assigned_families(members)
    assigned = raw.intersection(C_FAMILIES)
    new = all(m['Source'] == 'this_study' for m in members)
    for order, family in sorted(raw - assigned):
        omitted_assignments.append({'vOTU': vid, 'order': order, 'family': family})
    if not assigned:
        excluded.append({'vOTU': vid, 'assignments': sorted(raw), 'contigs': [m['Contigs id'] for m in members]})
        continue
    family_counts.update(assigned)
    if new:
        family_new.update(assigned)
    viral_classes = {m['Taxonomy'].split(';')[3] for m in members if m['Taxonomy'].split(';')[3]}
    assert len(viral_classes) <= 1
    virus = next(iter(viral_classes)) if viral_classes else VIRAL_GROUPS[-1]
    habitats = {m['Ecosystem'] for m in members}
    habitat = next(iter(habitats)) if len(habitats) == 1 else 'Multiple habitats'
    host = 'Multiple host families' if len(assigned) > 1 else display_group(next(iter(assigned)))
    left_counts[virus] += 1
    middle_counts[host] += 1
    right_counts[habitat] += 1
    left_links[virus, host] += 1
    right_links[host, habitat] += 1
    included.append({'vOTU': vid, 'new': new, 'families': sorted(assigned), 'b_host_group': host, 'viral_group': virus, 'habitat': habitat})

assert len(included) == 205 and len(excluded) == 7
assert sum(family_counts.values()) == 248
assert sum(left_counts.values()) == sum(middle_counts.values()) == sum(right_counts.values()) == 205
assert middle_counts['Multiple host families'] == 30

with pdfplumber.open(ORIGINAL) as handle:
    original = handle.pages[0]
    c_curves = [copy.deepcopy(x) for x in original.curves if x['x0'] >= 317 and x['top'] > 333 and x['x1'] < 560]
    c_lines = [copy.deepcopy(x) for x in original.lines if x['x0'] >= 317 and x['top'] > 333]
    c_chars = [copy.deepcopy(x) for x in original.chars if x['x0'] >= 317 and x['top'] > 333 and x['x1'] < 560]
    hexagons = sorted([copy.deepcopy(x) for x in original.curves if x['x0'] > 560 and x['top'] > 350 and x['stroke'] and not x['fill']], key=lambda x: x['top'])
    b_colors = [copy.deepcopy(x['non_stroking_color']) for x in original.rects[10:24]]
    legend_rects = [copy.deepcopy(x) for x in original.rects if x['x0'] < 315 and 695 < x['top'] < 720]
    legend_chars = [copy.deepcopy(x) for x in original.chars if x['x0'] < 315 and 695 < x['top'] < 720]
    b_title = [copy.deepcopy(x) for x in original.chars if x['text'] == 'b' and x['x0'] < 20 and 333 < x['top'] < 350]
assert len(hexagons) == len(C_FAMILIES) == 21

buffer = io.BytesIO()
pdf = canvas.Canvas(buffer, pagesize=(WIDTH, HEIGHT), pageCompression=1)


def color(value):
    if isinstance(value, (tuple, list)):
        if len(value) == 4:
            return CMYKColor(*value)
        return Color(*value)
    return Color(value, value, value)


def path_object(obj):
    path = pdf.beginPath()
    for command in obj['path']:
        op = command[0]
        pts = [(p[0], HEIGHT - p[1]) for p in command[1:]]
        if op == 'm':
            path.moveTo(*pts[0])
        elif op == 'l':
            path.lineTo(*pts[0])
        elif op == 'c':
            path.curveTo(*(v for pt in pts for v in pt))
        elif op == 'h':
            path.close()
        else:
            raise ValueError(op)
    return path


def primitive(obj):
    pdf.saveState()
    pdf.setLineWidth(obj['linewidth'])
    pdf.setLineJoin(0)
    pdf.setLineCap(0)
    if obj.get('dash'):
        pdf.setDash(*obj['dash'])
    pdf.setStrokeColor(color(obj['stroking_color']))
    pdf.setFillColor(color(obj['non_stroking_color']))
    pdf.drawPath(path_object(obj), stroke=int(obj['stroke']), fill=int(obj['fill']), fillMode=0 if obj.get('evenodd') else 1)
    pdf.restoreState()


def char_object(ch):
    font = 'ArialBold' if 'Bold' in ch['fontname'] else 'ArialItalic' if 'Italic' in ch['fontname'] else 'Arial'
    pdf.setFillColor(color(ch['non_stroking_color']))
    pdf.setFont(font, ch['size'])
    pdf.drawString(ch['matrix'][4], ch['matrix'][5], ch['text'])


def rect(x, top, width, height, fill=None, stroke=None, alpha=1):
    pdf.saveState()
    if fill is not None:
        pdf.setFillColor(fill)
        pdf.setFillAlpha(alpha)
    if stroke is not None:
        pdf.setStrokeColor(stroke)
    pdf.setLineWidth(.85)
    pdf.rect(x, HEIGHT - top - height, width, height, fill=int(fill is not None), stroke=int(stroke is not None))
    pdf.restoreState()


def label(x, center, value, size=8.0386, font='Arial', align='left', background=True):
    width = pdfmetrics.stringWidth(value, font, size)
    x0 = x - width if align == 'right' else x
    if background:
        rect(x0 - .8, center - size / 2 - .8, width + 1.6, size + 1.6, Color(1, 1, 1), alpha=.8)
    pdf.setFont(font, size)
    pdf.setFillColor(Color(0, 0, 0))
    (pdf.drawRightString if align == 'right' else pdf.drawString)(x, HEIGHT - center - size * .28, value)


def mixed_label(x, center, pieces, size=8.0386):
    width = sum(pdfmetrics.stringWidth(value, font, size) for value, font in pieces)
    rect(x - .8, center - size / 2 - .8, width + 1.6, size + 1.6, Color(1,1,1), alpha=.8)
    pdf.setFillColor(Color(0,0,0))
    for value,font in pieces:
        pdf.setFont(font,size)
        pdf.drawString(x,HEIGHT-center-size*.28,value)
        x += pdfmetrics.stringWidth(value,font,size)


def ribbon(x1, x2, t1, b1, t2, b2, fill):
    pdf.saveState()
    pdf.setFillColor(fill)
    pdf.setFillAlpha(.42)
    path = pdf.beginPath()
    path.moveTo(x1, HEIGHT - t1)
    path.curveTo(x1 + (x2-x1)*.45, HEIGHT - t1, x2 - (x2-x1)*.45, HEIGHT - t2, x2, HEIGHT - t2)
    path.lineTo(x2, HEIGHT - b2)
    path.curveTo(x2 - (x2-x1)*.45, HEIGHT - b2, x1 + (x2-x1)*.45, HEIGHT - b1, x1, HEIGHT - b1)
    path.close()
    pdf.drawPath(path, stroke=0, fill=1)
    pdf.restoreState()


def nodes(keys, counts, gap):
    scale = (686.509 - 354.794 - gap * (len(keys) - 1)) / sum(counts.values())
    result, cursor = {}, 354.794
    for key in keys:
        result[key] = (cursor, cursor + counts[key] * scale)
        cursor += counts[key] * scale + gap
    return result, scale


def draw_b():
    for ch in b_title:
        char_object(ch)
    left, lscale = nodes(VIRAL_GROUPS, left_counts, 11.309)
    middle, mscale = nodes(B_GROUPS, middle_counts, 6.22)
    right, rscale = nodes(HABITATS, right_counts, 6.22)
    fills = {key: color(value) for key, value in zip(B_GROUPS, b_colors)}
    left_y, middle_y = {k:v[0] for k,v in left.items()}, {k:v[0] for k,v in middle.items()}
    for v in VIRAL_GROUPS:
        for h in B_GROUPS:
            n = left_links[v, h]
            if n:
                ribbon(23.709, 123.734, left_y[v], left_y[v] + n*lscale, middle_y[h], middle_y[h]+n*mscale, fills[h])
                left_y[v] += n*lscale
                middle_y[h] += n*mscale
    middle_y, right_y = {k:v[0] for k,v in middle.items()}, {k:v[0] for k,v in right.items()}
    for h in B_GROUPS:
        for e in HABITATS:
            n = right_links[h, e]
            if n:
                ribbon(133.246, 301.684, middle_y[h], middle_y[h]+n*mscale, right_y[e], right_y[e]+n*rscale, fills[h])
                middle_y[h] += n*mscale
                right_y[e] += n*rscale
    for key, (top,bottom) in left.items():
        rect(14.197, top, 9.512, bottom-top, Color(1,1,1), Color(0,0,0))
        center=(top+bottom)/2
        if key == VIRAL_GROUPS[-1]:
            label(28.35, center-5.426, 'Thaspi-/Nipumfusi-', 9.0435)
            label(28.35, center+5.426, f'viridae ({left_counts[key]})', 9.0435)
        else:
            mixed_label(27.22, center, [(key,'ArialItalic'),(f' ({left_counts[key]})','Arial')],9.0435)
    for key,(top,bottom) in middle.items():
        rect(123.734, top, 9.512, bottom-top, fills[key])
        center=(top+bottom)/2
        if key in ['Geotherm. undefined families','JACIWG01 undefined families']:
            first='Geotherm.' if key.startswith('Geotherm') else 'JACIWG01'
            label(117.15, center-4.823, first, font='ArialItalic' if first=='Geotherm.' else 'Arial', align='right')
            label(117.15, center+4.823, f'undefined families ({middle_counts[key]})', align='right')
        else:
            count=f' ({middle_counts[key]})'
            if key.endswith('aceae'):
                pieces=[(key,'ArialItalic'),(count,'Arial')]
            elif key=='Cald. undefined families':
                pieces=[('Ca.','ArialItalic'),(' Cald. undefined families'+count,'Arial')]
            elif key=='Nitroso. undefined families':
                pieces=[('Nitroso.','ArialItalic'),(' undefined families'+count,'Arial')]
            elif key=='Conexivis. undefined families':
                pieces=[('Conexivis.','ArialItalic'),(' undefined families'+count,'Arial')]
            else:
                pieces=[(key+count,'Arial')]
            mixed_label(136.6587,center,pieces)
    for key,(top,bottom) in right.items():
        rect(301.684, top, 9.512, bottom-top, Color(1,1,1), Color(0,0,0))
        label(299.11, (top+bottom)/2, f'{key} ({right_counts[key]})', align='right')
    for obj in legend_rects:
        primitive(obj)
    for ch in legend_chars:
        char_object(ch)


def draw_c():
    # Replay the original tree, arrows and label backgrounds at their original
    # coordinates. Only hexagon values and new-vOTU sectors are regenerated.
    for obj in c_curves:
        primitive(obj)
    for obj in c_lines:
        primitive(obj)
    for ch in c_chars:
        char_object(ch)
    for family, obj in zip(C_FAMILIES, hexagons):
        cx, top = (obj['x0']+obj['x1'])/2, (obj['top']+obj['bottom'])/2
        cy = HEIGHT-top
        radius=(obj['x1']-obj['x0'])/2
        shape=path_object(obj)
        pdf.saveState()
        pdf.setFillColor(Color(1,1,1))
        pdf.drawPath(shape,stroke=0,fill=1)
        if family_new[family]:
            pdf.saveState()
            pdf.clipPath(shape,stroke=0,fill=0)
            pdf.setFillColor(CMYKColor(.078,.305,.215,0))
            pdf.wedge(cx-radius*1.3, cy-radius*1.3, cx+radius*1.3, cy+radius*1.3, 0, 360*family_new[family]/family_counts[family], stroke=0,fill=1)
            pdf.restoreState()
        pdf.setStrokeColor(color(obj['stroking_color']))
        pdf.setLineWidth(obj['linewidth'])
        pdf.drawPath(shape,stroke=1,fill=0)
        pdf.setFont('Arial',7)
        pdf.setFillColor(Color(0,0,0))
        pdf.drawCentredString(cx,cy-2.4,str(family_counts[family]))
        pdf.restoreState()


draw_b()
draw_c()
pdf.showPage()
pdf.save()

# Retain the currently updated panel a exactly. Remove the operators for b/c
# and their earlier added footnotes instead of hiding stale text with clipping.
reader=PdfReader(CURRENT)
writer=PdfWriter(clone_from=reader)
page=writer.pages[0]
contents=page.get_contents()
ops=contents.operations
index=next(i for i,(args,op) in enumerate(ops) if op==b'Tj' and str(args[0])=='b')
start=index
while ops[start][1]!=b'BT':
    start-=1
contents.operations=ops[:start]
page.replace_contents(contents)
page.merge_page(PdfReader(buffer).pages[0])
writer.add_metadata({'/Title':'Fig1 - updated counts with original panel b and c categories and layout'})
with TARGET.open('wb') as handle:
    writer.write(handle)

audit={
    'source':str(SOURCE),
    'source_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
    'original_figure':str(ORIGINAL),
    'original_figure_sha256':hashlib.sha256(ORIGINAL.read_bytes()).hexdigest(),
    'panel_a':'Retained byte-for-byte at the PDF content-operator level from the preceding updated figure.',
    'source_contigs':len(records),
    'source_vOTUs':len(grouped),
    'included_vOTUs':len(included),
    'included_new_vOTUs':sum(x['new'] for x in included),
    'excluded_vOTUs':excluded,
    'omitted_family_assignments':omitted_assignments,
    'scope':'Only host-family categories already shown in the original panel c, including its two order-only incertae sedis categories. All other assignments excluded. For a vOTU with both in-scope and out-of-scope families, only in-scope assignments are retained.',
    'order_merge':{'Caldiarchaeales':'Caldarchaeales'},
    'b_layout':'Original column x coordinates, panel bounds, node categories, category order, colors, legend coordinates and label styles. Node heights and connecting ribbons updated to current counts.',
    'b_count_rule':'Each included vOTU is counted once. vOTUs with more than one retained family use the original Multiple host families group. Named display groups and the original undefined-family display groups retain their original order.',
    'b_viral_group_counts':dict(left_counts),
    'b_host_group_counts':dict(middle_counts),
    'b_habitat_counts':dict(right_counts),
    'c_layout':'Original tree, branch coordinates, label positions, family order, arrows and highlights replayed from the original PDF. Only hexagon counts and new-vOTU sectors updated.',
    'c_host_family_assignments':sum(family_counts.values()),
    'c_counts':[{'order':o,'family':f,'count':family_counts[o,f],'new':family_new[o,f]} for o,f in C_FAMILIES],
    'included_vOTU_assignments':included,
}
AUDIT.write_text(json.dumps(audit,indent=2)+'\n')
print(json.dumps({k:audit[k] for k in ['included_vOTUs','included_new_vOTUs','c_host_family_assignments','b_viral_group_counts','b_host_group_counts','b_habitat_counts']}))
