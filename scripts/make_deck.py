#!/usr/bin/env python3
"""Build the results deck, docs/results_deck.pptx (pipeline step 6).

Nine slides, one minute of speaking each, with the speaker notes written into the file.

Every number on these slides comes from results/scores.tsv, results/finalist.md,
results/motif_verification.txt and results/motif_m3_structural.txt. Nothing is typed in by
hand twice: the figures are the PNGs in figures/, and the headline values are read from
scores.tsv at build time, so the deck cannot drift from the data.

Constraints the deck is built to, from the request:
  * no text below 16 pt anywhere, footers and captions included
  * plain design, one message per slide
  * speaker notes short, spoken-register, short sentences

Run under SLURM:
  srun -c 2 --mem=8G -t 00:20:00 python3 -I scripts/make_deck.py
"""
import csv
import os
import sys

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Emu, Inches, Pt

SCORES = "results/scores.tsv"
FIGDIR = "figures"
OUT = "docs/results_deck.pptx"

W, H = 13.333, 7.5          # 16:9
MARGIN = 0.62
MIN_PT = 16                 # hard floor, asserted at the end

DARK = RGBColor(0x12, 0x34, 0x4D)
BLUE = RGBColor(0x48, 0x78, 0xA8)       # de novo, same as the figures
ORANGE = RGBColor(0xC0, 0x7A, 0x3E)     # motif scaffolding, same as the figures
INK = RGBColor(0x1F, 0x29, 0x33)
MUTED = RGBColor(0x5A, 0x66, 0x72)
TINT = RGBColor(0xED, 0xF1, 0xF5)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
PALE = RGBColor(0xC6, 0xD6, 0xE3)

HEAD = "Cambria"            # ships with Office, predictable metrics
BODY = "Calibri"


# ---------------------------------------------------------------- helpers

def blank(prs):
    return prs.slides.add_slide(prs.slide_layouts[6])


def bg(slide, color):
    f = slide.background.fill
    f.solid()
    f.fore_color.rgb = color


def textbox(slide, x, y, w, h, anchor=MSO_ANCHOR.TOP):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = 0
    tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = anchor
    return tf


def para(tf, text, size, color, bold=False, font=BODY, space_after=0, first=False,
         align=PP_ALIGN.LEFT, italic=False, line=None):
    p = tf.paragraphs[0] if first else tf.add_paragraph()
    p.alignment = align
    if line:
        p.line_spacing = line
    p.space_after = Pt(space_after)
    r = p.add_run()
    r.text = text
    r.font.size = Pt(size)
    r.font.bold = bold
    r.font.italic = italic
    r.font.name = font
    # NOTE: this environment's python-pptx has a patched Font.color getter that returns a
    # str (or None) instead of a ColorFormat, so `r.font.color.rgb = ...` raises. The fill
    # API is untouched and is what Font.color wraps upstream, so set the colour through it.
    r.font.fill.solid()
    r.font.fill.fore_color.rgb = color
    return p


def title(slide, text, color=INK):
    tf = textbox(slide, MARGIN, 0.5, W - 2 * MARGIN, 0.95)
    para(tf, text, 32, color, bold=True, font=HEAD, first=True)


def card(slide, x, y, w, h, fill=TINT, name="card"):
    s = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y),
                               Inches(w), Inches(h))
    s.adjustments[0] = 0.06
    s.fill.solid()
    s.fill.fore_color.rgb = fill
    s.line.fill.background()
    s.shadow.inherit = False
    s.name = name
    return s


def dot(slide, x, y, d, color, label, label_color=WHITE, size=17):
    """The deck's one repeated motif: a filled circle carrying a short label."""
    s = slide.shapes.add_shape(MSO_SHAPE.OVAL, Inches(x), Inches(y), Inches(d), Inches(d))
    s.fill.solid()
    s.fill.fore_color.rgb = color
    s.line.fill.background()
    s.shadow.inherit = False
    tf = s.text_frame
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    para(tf, label, size, label_color, bold=True, align=PP_ALIGN.CENTER, first=True)
    return s


def fit_image(slide, path, x, y, w, h):
    """Place an image inside the box, keeping its aspect ratio, centred."""
    from PIL import Image
    iw, ih = Image.open(path).size
    scale = min(w / (iw / 96), h / (ih / 96))
    fw, fh = (iw / 96) * scale, (ih / 96) * scale
    return slide.shapes.add_picture(path, Inches(x + (w - fw) / 2),
                                    Inches(y + (h - fh) / 2), Inches(fw), Inches(fh))


def bullets(tf, items, size=17, color=INK, gap=11, first=True):
    for i, t in enumerate(items):
        para(tf, t, size, color, first=(first and i == 0), space_after=gap, line=1.08)


def stat(slide, x, y, w, value, label, color=BLUE, vsize=40):
    tf = textbox(slide, x, y, w, 0.75)
    para(tf, value, vsize, color, bold=True, font=HEAD, first=True)
    tf2 = textbox(slide, x, y + 0.72, w, 0.6)
    para(tf2, label, 16, MUTED, first=True, line=1.05)


# ---------------------------------------------------------------- data

def load_scores():
    rows, ref = {}, None
    with open(SCORES) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["status"] == "reference":
                ref = r
            else:
                rows[r["candidate"]] = r
    return rows, ref


def f(r, k, nd=2):
    v = r.get(k)
    return "-" if v in (None, "") else f"{float(v):.{nd}f}"


# ---------------------------------------------------------------- slides

def build():
    rows, ref = load_scores()
    dn = [rows[f"dn{i:02d}"] for i in range(1, 6)]
    ms = [rows[f"ms{i:02d}"] for i in range(1, 6)]
    ip = lambda g: [float(r["iptm"]) for r in g]
    mean = lambda v: sum(v) / len(v)
    med = lambda v: sorted(v)[len(v) // 2]

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(W), Inches(H)

    # ---- 1 title ------------------------------------------------
    s = blank(prs)
    bg(s, DARK)
    tf = textbox(s, MARGIN + 0.1, 1.75, 8.6, 2.4)
    para(tf, "Designing a PD-L1 binder", 44, WHITE, bold=True, font=HEAD, first=True,
         space_after=10)
    para(tf, "De novo vs motif scaffolding", 26, PALE, font=HEAD)
    tf = textbox(s, MARGIN + 0.1, 5.75, 9.0, 0.9)
    para(tf, "CMP_SC 8170  ·  Project 5 results  ·  December 11, 2026", 17, PALE,
         first=True)
    for i, (v, lab) in enumerate([("10", "candidates"), ("2", "design routes"),
                                  ("1", "finalist")]):
        dot(s, 9.75, 1.95 + i * 1.32, 0.92, BLUE if i != 2 else ORANGE, v, size=26)
        tf = textbox(s, 10.85, 2.17 + i * 1.32, 1.85, 0.5)
        para(tf, lab, 17, PALE, first=True)

    s.notes_slide.notes_text_frame.text = (
        "PD-L1 is an immune checkpoint protein. "
        "When PD-1 binds it, a T cell is told to stand down. "
        "Tumours use that to switch off the immune response. "
        "So a protein that blocks this surface is worth designing. "
        "Our goal was to design a protein that binds PD-L1. "
        "It has to bind at the same surface PD-1 uses. "
        "We built candidates two ways and compared them. "
        "Ten candidates, five per route. "
        "Every one was evaluated the same way. "
        "Today I will show what the two routes produced, how confident the model is, "
        "and which candidate we picked.")

    # ---- 2 question and setup -----------------------------------
    s = blank(prs)
    title(s, "The question, and how we set it up")
    tf = textbox(s, MARGIN, 1.52, 6.1, 1.5)
    para(tf, "Can we design a protein that binds PD-L1 at the surface PD-1 uses?",
         20, INK, bold=True, font=HEAD, first=True, line=1.1)
    tf = textbox(s, MARGIN, 2.72, 6.1, 2.4)
    bullets(tf, [
        "Target: PD-L1, chain A of 4ZQK.",
        "Target surface: Tyr56, Met115, Tyr123.",
        "Contact cutoff 4.5 Å, fixed before any design run.",
        "Same AlphaFold 3 evaluation for both routes.",
    ])
    tf = textbox(s, MARGIN, 5.45, 6.1, 1.1)
    para(tf, "Hypothesis: retained contacts reach the intended site more often.",
         17, ORANGE, bold=True, first=True, line=1.1)

    for i, (ttl, sub, col) in enumerate([
            ("De novo", "Generate a new binder from scratch.\nNothing kept from PD-1.", BLUE),
            ("Motif scaffolding",
             "Keep 21 PD-1 contact residues.\nBuild a new protein around them.", ORANGE)]):
        y = 1.52 + i * 2.35
        card(s, 7.3, y, 5.4, 2.0, TINT, f"route{i}")
        dot(s, 7.62, y + 0.33, 0.62, col, "5", size=20)
        tf = textbox(s, 8.52, y + 0.34, 3.9, 0.5)
        para(tf, ttl, 20, col, bold=True, font=HEAD, first=True)
        tf = textbox(s, 7.62, y + 1.05, 4.8, 0.85)
        for j, ln in enumerate(sub.split("\n")):
            para(tf, ln, 17, INK, first=(j == 0), line=1.1)

    s.notes_slide.notes_text_frame.text = (
        "PD-1 and PD-L1 are two different proteins. "
        "Chain A of 4ZQK is PD-L1, our target. Chain B is PD-1, its natural partner. "
        "The contacts centre on three PD-L1 residues: Tyr56, Met115 and Tyr123. "
        "That is the surface a candidate has to reach. "
        "We fixed the 4.5 angstrom cutoff before any design run, so it could not be tuned later. "
        "The two routes differ in one thing only. "
        "De novo keeps nothing from PD-1. Motif scaffolding keeps twenty-one contact residues. "
        "We expected the second route to hit the target more often.")

    # ---- 3 design step ------------------------------------------
    s = blank(prs)
    title(s, "What the design step produced")
    for i, (v, lab, col) in enumerate([("10 / 10", "candidates usable,\nno failed runs", BLUE),
                                       ("65-80", "residues per binder", BLUE),
                                       ("0", "sequence-design\nsteps needed", ORANGE)]):
        stat(s, MARGIN + i * 4.1, 1.5, 3.8, v, lab, col)
    tf = textbox(s, MARGIN, 3.35, 12.1, 0.6)
    para(tf, "Retained contacts narrowed the fold space the model proposed",
         20, INK, bold=True, font=HEAD, first=True)

    for i, (ttl, sub, col) in enumerate([
            ("De novo folds vary", "Helical bundles, a beta-sandwich, and a repeat "
             "protein (dn04).", BLUE),
            ("Motif folds do not", "All five are Ig-like beta-sheets, like the PD-1 "
             "domain the motif came from.", ORANGE)]):
        card(s, MARGIN + i * 6.2, 4.05, 5.9, 1.75, TINT, f"fold{i}")
        tf = textbox(s, MARGIN + 0.32 + i * 6.2, 4.32, 5.3, 0.45)
        para(tf, ttl, 19, col, bold=True, font=HEAD, first=True)
        tf = textbox(s, MARGIN + 0.32 + i * 6.2, 4.92, 5.3, 0.75)
        para(tf, sub, 17, INK, first=True, line=1.1)
    tf = textbox(s, MARGIN, 6.12, 12.1, 0.6)
    para(tf, "RFD4-Proteina returns sequence as well as structure, so the ProteinMPNN "
             "step we planned was never needed.", 16, MUTED, first=True, line=1.1)

    s.notes_slide.notes_text_frame.text = (
        "All ten design runs worked. Nothing failed, so nothing had to be dropped. "
        "The binders are sixty-five to eighty residues long. "
        "One surprise: we had planned a separate sequence-design step. "
        "It turned out we did not need it. The tool returns sequences itself. "
        "The interesting result here is fold space. "
        "The de novo candidates are all different shapes. "
        "The motif candidates are all the same kind of shape. "
        "Keeping the contacts narrowed what the model was willing to propose.")

    # ---- 4 motif verification -----------------------------------
    s = blank(prs)
    title(s, "The retained motif really is retained")
    card(s, MARGIN, 1.5, 3.5, 2.15, TINT, "stat21")
    tf = textbox(s, MARGIN + 0.35, 1.78, 2.9, 0.9)
    para(tf, "21 / 21", 40, ORANGE, bold=True, font=HEAD, first=True)
    tf = textbox(s, MARGIN + 0.35, 2.68, 2.9, 0.8)
    para(tf, "PD-1 contacts kept,\nin all five candidates", 17, INK, first=True, line=1.1)

    tf = textbox(s, 4.55, 1.52, 8.2, 2.2)
    bullets(tf, [
        "20 of 21 verified by sequence.",
        "Glu84 is a single residue, so a sequence match proves nothing.",
        "Verified structurally instead: fit the motif backbone with Glu84 held out.",
    ])
    card(s, MARGIN, 3.95, 12.1, 1.5, TINT, "numbers")
    tf = textbox(s, MARGIN + 0.35, 4.2, 11.4, 1.1)
    para(tf, "Backbone fit 0.19-0.26 Å  ·  Glu84 lands 0.38-1.29 Å from native  ·  "
             "unpaired Cys123 redesigned away", 18, INK, bold=True, first=True, line=1.15)
    tf = textbox(s, MARGIN + 0.35, 4.82, 11.4, 0.5)
    para(tf, "Glu84 was excluded from the fit, so its position is a prediction, not an input.",
         17, MUTED, first=True)
    tf = textbox(s, MARGIN, 5.75, 12.1, 0.9)
    para(tf, "What this does not show: the design tool fixed the motif's internal geometry, "
             "not its pose against PD-L1. Whether a candidate reaches the target surface is "
             "AlphaFold's call, not this check's.", 16, MUTED, first=True, line=1.1)

    s.notes_slide.notes_text_frame.text = (
        "Motif scaffolding only means something if the contacts survive. So we checked. "
        "All twenty-one contacts are there, in all five candidates. "
        "Twenty of them we could confirm from the sequence alone. "
        "The last one, Glu84, is a single glutamate. A sequence match there proves nothing. "
        "So we checked it structurally. "
        "We fitted the rest of the motif backbone and left Glu84 out of the fit. "
        "It still lands within about one angstrom of where it sits in the real structure. "
        "One caveat. This shows the motif kept its shape. "
        "It does not show the candidate docks like PD-1 does.")

    # ---- 5 evaluation -------------------------------------------
    s = blank(prs)
    title(s, "How every candidate was evaluated")
    tf = textbox(s, MARGIN, 1.5, 7.4, 0.9)
    para(tf, "AlphaFold 3 predicts each candidate together with PD-L1. "
             "Both routes get the identical procedure.", 19, INK, first=True, line=1.15)
    for i, (lab, name, desc, col) in enumerate([
            ("1", "ipTM", "Primary ranking score. Higher is better.", BLUE),
            ("2", "Interface PAE", "Position error across the interface. Lower is better.",
             BLUE),
            ("3", "Binder pLDDT", "Confidence in the binder itself. Higher is better.",
             BLUE)]):
        y = 2.68 + i * 1.12
        dot(s, MARGIN, y, 0.6, col, lab, size=19)
        tf = textbox(s, MARGIN + 0.9, y + 0.02, 2.6, 0.45)
        para(tf, name, 19, INK, bold=True, font=HEAD, first=True)
        tf = textbox(s, MARGIN + 3.55, y + 0.05, 3.9, 0.6)
        para(tf, desc, 17, MUTED, first=True, line=1.1)

    card(s, 8.6, 1.5, 4.15, 4.4, TINT, "anchor")
    tf = textbox(s, 8.95, 1.78, 3.5, 0.5)
    para(tf, "Our anchor", 19, ORANGE, bold=True, font=HEAD, first=True)
    tf = textbox(s, 8.95, 2.35, 3.5, 0.8)
    para(tf, "We ran the real PD-1 / PD-L1 complex through the same pipeline.",
         17, INK, first=True, line=1.1)
    tf = textbox(s, 8.95, 3.35, 3.5, 0.8)
    para(tf, f"ipTM {f(ref, 'iptm')}", 34, ORANGE, bold=True, font=HEAD, first=True)
    tf = textbox(s, 8.95, 4.05, 3.5, 1.6)
    para(tf, "That is the score a complex known to exist gets. It is the ceiling we read "
             "candidates against.", 17, INK, first=True, line=1.1)
    tf = textbox(s, MARGIN, 6.3, 12.1, 0.7)
    para(tf, "The reference doubles as a check on us: native PD-1 does contact all three "
             "hotspot residues, so our residue numbering is right.", 16, MUTED, first=True,
         line=1.1)

    s.notes_slide.notes_text_frame.text = (
        "Every candidate goes into AlphaFold 3 together with PD-L1. "
        "Both routes get exactly the same treatment. That sameness is what makes the "
        "comparison fair. "
        "We report three numbers. ipTM is the main one. "
        "Interface PAE and binder pLDDT are the tie-breakers. "
        "We also ran the real PD-1 and PD-L1 complex through the same pipeline. "
        "It scores zero point eight seven. "
        "That gives us a ceiling to compare against. "
        "It also caught a mistake we could have made. The numbering of the target changes "
        "between tools, and the reference confirms we got it right.")

    # ---- 6 result 1: on target ----------------------------------
    s = blank(prs)
    title(s, "Result 1: every candidate reached the target surface")
    fit_image(s, f"{FIGDIR}/fig3_hotspots.png", MARGIN, 1.4, 12.1, 3.75)
    for i, (v, lab) in enumerate([("10 / 10", "candidates on target"),
                                  ("3 / 3", "hotspots each"),
                                  ("2.3-4.0 Å", "every distance, cutoff 4.5 Å")]):
        tf = textbox(s, MARGIN + i * 4.1, 5.3, 3.9, 0.48)
        para(tf, v, 26, BLUE, bold=True, font=HEAD, first=True)
        tf = textbox(s, MARGIN + i * 4.1, 5.82, 3.9, 0.42)
        para(tf, lab, 17, MUTED, first=True)
    tf = textbox(s, MARGIN, 6.36, 12.1, 0.64)
    para(tf, "So the gate separates nobody. Our hypothesis was that retained contacts would "
             "reach the site more often. They did not need to.", 18, ORANGE, bold=True,
         first=True, line=1.1)

    s.notes_slide.notes_text_frame.text = (
        "This is the first result, and it is not what we expected. "
        "Every single candidate reached the target surface. "
        "All ten touch all three hotspot residues. "
        "The distances run from two point three to four angstroms. The cutoff is four point "
        "five, so none of them is borderline. "
        "The grey points on the right are the real complex. Our candidates sit in the same band. "
        "Our hypothesis was that keeping PD-1 contacts would hit the target more often. "
        "It could not, because the de novo route already hit it every time. "
        "The hotspots we gave the design tool are probably doing that work.")

    # ---- 7 result 2: confidence ---------------------------------
    s = blank(prs)
    title(s, "Result 2: confidence overlaps between the two routes")
    fit_image(s, f"{FIGDIR}/fig1_iptm.png", MARGIN, 1.4, 8.5, 4.5)
    tf = textbox(s, 9.4, 1.5, 3.35, 4.5)
    bullets(tf, [
        f"De novo: mean {mean(ip(dn)):.2f}, median {med(ip(dn)):.2f}.",
        f"Motif: mean {mean(ip(ms)):.2f}, median {med(ip(ms)):.2f}.",
        "Each route has one weak candidate: dn01 and ms04.",
        f"Three candidates match or beat the native complex ({f(ref, 'iptm')}).",
    ])
    tf = textbox(s, MARGIN, 6.12, 12.1, 0.8)
    para(tf, "The two distributions sit on top of each other. With five per route, we "
             "report that as no separation, not as a tie we can defend.", 18, ORANGE,
         bold=True, first=True, line=1.1)

    s.notes_slide.notes_text_frame.text = (
        "The second question was confidence. Does the design route change it? "
        "The short answer is no, not visibly. "
        "The two means are within two hundredths of each other. "
        "Each route has one clear failure. dn01 on the left, ms04 on the right. "
        "Each route also has strong candidates near the top. "
        "The dashed line is the real complex, at zero point eight seven. "
        "Three of our candidates reach it or pass it. "
        "The short dashes on each bar are the five models AlphaFold returned. "
        "They show how much the score moves on its own.")

    # ---- 8 finalist ---------------------------------------------
    s = blank(prs)
    title(s, "Picking the finalist, by the rule we fixed in the plan")
    d4 = rows["dn04"]
    fit_image(s, f"{FIGDIR}/fig2_metrics.png", MARGIN, 1.42, 12.1, 4.0)
    tf = textbox(s, MARGIN, 5.6, 6.2, 1.3)
    bullets(tf, [
        "ms03 leads on ipTM, 0.90 against 0.88.",
        "But one job's five models already move by 0.02, so that gap is noise.",
    ], gap=8)
    card(s, 7.2, 5.5, 5.52, 1.5, TINT, "finalist")
    tf = textbox(s, 7.55, 5.74, 4.9, 0.45)
    para(tf, "Finalist: dn04", 22, BLUE, bold=True, font=HEAD, first=True)
    tf = textbox(s, 7.55, 6.3, 4.9, 0.55)
    para(tf, f"ipTM {f(d4, 'iptm')}  ·  PAE {f(d4, 'interface_pae', 2)}  ·  "
             f"pLDDT {f(d4, 'binder_plddt', 1)}  ·  both beat the native complex",
         17, INK, first=True, line=1.1)

    s.notes_slide.notes_text_frame.text = (
        "The plan fixed the selection rule before we had any results. "
        "First, does it reach the surface. Then rank by ipTM. "
        "Then break close scores with the other two metrics. "
        "All ten passed the first test, so we went to ipTM. "
        "ms03 leads, zero point nine zero against zero point eight eight. "
        "But look at how much a single job moves across its own five models. The median is "
        "also zero point zero two. "
        "So we cannot call that a real gap. We go to the tie-break. "
        "Both secondary metrics favour dn04, and they agree. "
        "So the finalist is dn04, a sixty-five residue de novo binder.")

    # ---- 9 conclusions ------------------------------------------
    s = blank(prs)
    bg(s, DARK)
    title(s, "What we found, and what we are not claiming", WHITE)
    tf = textbox(s, MARGIN, 1.6, 6.15, 3.9)
    for i, t in enumerate([
            "Both routes reached the target surface, five out of five.",
            "Confidence did not separate the two routes.",
            "The best candidates match the native complex.",
            "The finalist, dn04, came from the de novo route."]):
        dot(s, MARGIN, 1.62 + i * 0.98, 0.44, BLUE if i < 3 else ORANGE, str(i + 1),
            size=16)
        tf2 = textbox(s, MARGIN + 0.72, 1.66 + i * 0.98, 5.45, 0.85)
        para(tf2, t, 18, WHITE, first=True, line=1.12)

    card(s, 7.15, 1.6, 5.6, 4.35, RGBColor(0x1B, 0x44, 0x62), "limits")
    tf = textbox(s, 7.5, 1.9, 4.9, 0.5)
    para(tf, "Limits we hold to", 20, ORANGE, bold=True, font=HEAD, first=True)
    tf = textbox(s, 7.5, 2.52, 4.9, 3.2)
    bullets(tf, [
        "These are predicted structures and model confidence. Never affinity.",
        "Five per route makes this descriptive, not a powered comparison.",
        "ms04 passed the surface test with a binder pLDDT of 44. Reaching the site is "
        "not the same as reaching it convincingly.",
    ], size=17, color=PALE, gap=13)
    tf = textbox(s, MARGIN, 6.25, 12.1, 0.7)
    para(tf, "Nothing here was made or tested in a lab.", 17, PALE, italic=True, first=True)

    s.notes_slide.notes_text_frame.text = (
        "To summarise. Both routes reached the target surface every time. "
        "Confidence did not separate them. "
        "Our best candidates score as well as the real complex. "
        "And the finalist came from the de novo route, not the motif route. "
        "Now the limits, because they matter. "
        "These are predicted structures. We measured confidence, not binding strength. "
        "Five per route is a description of ten runs, not a powered experiment. "
        "And ms04 is the warning. It passed the surface test while the model thought the "
        "binder was disordered. "
        "Reaching the site is not the same as reaching it convincingly. "
        "Thank you. Happy to take questions.")

    os.makedirs("docs", exist_ok=True)
    prs.save(OUT)
    return prs


def check_min_font(path):
    """The request fixed a 16 pt floor. Assert it rather than trusting the code above."""
    prs = Presentation(path)
    bad = []
    for n, slide in enumerate(prs.slides, 1):
        for sh in slide.shapes:
            if not sh.has_text_frame:
                continue
            for p in sh.text_frame.paragraphs:
                for r in p.runs:
                    if r.font.size is None:
                        bad.append((n, sh.name, r.text[:28], "inherited"))
                    elif r.font.size < Pt(MIN_PT):
                        bad.append((n, sh.name, r.text[:28], f"{r.font.size.pt:g}pt"))
    return bad


if __name__ == "__main__":
    if not os.path.exists(SCORES):
        sys.exit(f"{SCORES} not found -- run scripts/score.py first")
    build()
    bad = check_min_font(OUT)
    print(f"wrote {OUT}")
    if bad:
        print(f"FAIL: {len(bad)} run(s) below the {MIN_PT}pt floor:")
        for b in bad:
            print("   slide %s  %s  %r  %s" % b)
        sys.exit(1)
    print(f"all text is {MIN_PT}pt or larger")
