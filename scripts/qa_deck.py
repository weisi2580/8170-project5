#!/usr/bin/env python3
"""Layout QA for docs/results_deck.pptx, without PowerPoint or LibreOffice.

This cluster has no renderer on the compute nodes, and the login node must not run one, so
the deck cannot be converted to images the usual way. Instead this reads the real shape
geometry back out of the .pptx and checks it numerically, then draws a preview from those
same coordinates so a human (or the model) can look at the slide.

Checks, all of them things that are user-visible when they go wrong:
  * any run below the 16 pt floor the request fixed
  * any shape outside the slide, or closer than the margin to an edge
  * text that does not fit its box, measured by wrapping it with real font metrics
  * text boxes that overlap each other (text over a card is fine; the card is a background)

Font metrics: only DejaVu Sans is installed here, and DejaVu is wider than Calibri and Arial
at the same point size. So a box that fits in DejaVu fits in the real fonts too -- the check
errs on the side of flagging, which is the right direction.

  usage: python3 -I scripts/qa_deck.py [--preview DIR]
"""
import argparse
import os
import sys

from PIL import Image, ImageDraw, ImageFont
from pptx import Presentation
from pptx.enum.dml import MSO_FILL
from pptx.enum.text import MSO_ANCHOR
from pptx.util import Emu

DECK = "docs/results_deck.pptx"
MIN_PT = 16
MARGIN = 0.5          # inches from any slide edge
PPI = 110             # preview render scale
FONT_PATH = None      # resolved at run time


def emu_in(v):
    return v / 914400.0 if v is not None else None


def resolve_font():
    global FONT_PATH
    import matplotlib.font_manager as fm
    for name in ("Liberation Sans", "Arial", "Carlito", "Calibri", "DejaVu Sans"):
        try:
            p = fm.findfont(name, fallback_to_default=False)
            if p and os.path.exists(p):
                FONT_PATH = p
                return name
        except Exception:
            continue
    FONT_PATH = fm.findfont("DejaVu Sans")
    return "DejaVu Sans (fallback)"


_cache = {}


def font_at(pt, bold=False):
    key = (round(pt, 1), bold)
    if key not in _cache:
        _cache[key] = ImageFont.truetype(FONT_PATH, max(1, int(round(pt * PPI / 72.0))))
    return _cache[key]


def wrap(draw, text, fnt, max_px):
    """Greedy wrap, returning the lines. Mirrors how a text box breaks lines."""
    out = []
    for hard in text.split("\n"):
        words, line = hard.split(), ""
        if not words:
            out.append("")
            continue
        for w in words:
            trial = f"{line} {w}".strip()
            if draw.textlength(trial, font=fnt) <= max_px or not line:
                line = trial
            else:
                out.append(line)
                line = w
        out.append(line)
    return out


def hexof(fmt):
    """Hex string for a solid fill, or None. Written against this environment's patched
    python-pptx, where Font.color returns a str instead of a ColorFormat."""
    try:
        if fmt.type is not None and fmt.type == MSO_FILL.SOLID:
            return "#" + str(fmt.fore_color.rgb)
    except Exception:
        pass
    return None


def bg_of(slide):
    return hexof(slide.background.fill) or "#FFFFFF"


def fill_of(sh):
    if sh.shape_type == 13 or sh.has_text_frame and sh.name.startswith("TextBox"):
        return None
    return hexof(sh.fill)


def shape_runs(sh, want_color=False):
    """[(text, pt, bold, line_spacing, space_after[, color])] for every run, in order."""
    out = []
    if not sh.has_text_frame:
        return out
    for p in sh.text_frame.paragraphs:
        ls = p.line_spacing if isinstance(p.line_spacing, float) else 1.2
        sa = p.space_after.pt if p.space_after is not None else 0
        for r in p.runs:
            pt = r.font.size.pt if r.font.size is not None else None
            rec = (r.text, pt, bool(r.font.bold), ls, sa)
            out.append(rec + (hexof(r.font.fill),) if want_color else rec)
    return out


def measure(draw, sh):
    """Estimated rendered text height in inches, and the widest line in inches."""
    w_in = emu_in(sh.width)
    if w_in is None:
        return 0.0, 0.0
    max_px = w_in * PPI
    total_px, widest = 0.0, 0.0
    for text, pt, bold, ls, sa in shape_runs(sh):
        if pt is None or not text.strip():
            total_px += (pt or 12) * PPI / 72.0 * ls
            continue
        fnt = font_at(pt, bold)
        lines = wrap(draw, text, fnt, max_px)
        total_px += len(lines) * pt * PPI / 72.0 * ls + sa * PPI / 72.0
        widest = max([widest] + [draw.textlength(l, font=fnt) for l in lines])
    return total_px / PPI, widest / PPI


def rect(sh):
    return (emu_in(sh.left), emu_in(sh.top), emu_in(sh.width), emu_in(sh.height))


def overlap(a, b):
    ax, ay, aw, ah = a
    bx, by, bw, bh = b
    ox = min(ax + aw, bx + bw) - max(ax, bx)
    oy = min(ay + ah, by + bh) - max(ay, by)
    return ox > 0.02 and oy > 0.02


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--deck", default=DECK)
    ap.add_argument("--preview", default=None, help="write slide previews to this directory")
    a = ap.parse_args()

    used = resolve_font()
    prs = Presentation(a.deck)
    SW, SH = emu_in(prs.slide_width), emu_in(prs.slide_height)
    print(f"{a.deck}: {len(prs.slides.__iter__.__self__._sldIdLst)} slides, "
          f"{SW:.2f} x {SH:.2f} in, measuring with {used}")

    scratch = Image.new("RGB", (10, 10))
    d0 = ImageDraw.Draw(scratch)
    problems = []

    for n, slide in enumerate(prs.slides, 1):
        texts = []
        for sh in slide.shapes:
            x, y, w, h = rect(sh)
            if None in (x, y, w, h):
                continue
            kind = ("picture" if sh.shape_type == 13 else
                    "text" if sh.has_text_frame and sh.text_frame.text.strip() else "shape")

            if x < -0.01 or y < -0.01 or x + w > SW + 0.01 or y + h > SH + 0.01:
                problems.append(f"slide {n}: {sh.name} runs off the slide "
                                f"({x:.2f},{y:.2f},{w:.2f}x{h:.2f})")
            elif min(x, y, SW - (x + w), SH - (y + h)) < MARGIN - 0.01:
                problems.append(f"slide {n}: {sh.name} is {min(x, y, SW - (x + w), SH - (y + h)):.2f}in "
                                f"from an edge, under the {MARGIN}in margin")

            for text, pt, *_ in shape_runs(sh):
                if pt is None:
                    problems.append(f"slide {n}: {sh.name} has a run with inherited size: "
                                    f"{text[:30]!r}")
                elif pt < MIN_PT:
                    problems.append(f"slide {n}: {sh.name} run at {pt:g}pt, under {MIN_PT}pt")

            if kind == "text":
                need_h, need_w = measure(d0, sh)
                if need_h > h + 0.03:
                    problems.append(f"slide {n}: {sh.name} text needs {need_h:.2f}in but the "
                                    f"box is {h:.2f}in -- overflow: "
                                    f"{sh.text_frame.text[:40]!r}")
                # overlap is judged on the ink, not the declared box: a text box sized
                # generously around short text does not visually collide with anything
                texts.append((sh.name, (x, y, w, need_h)))

        for i in range(len(texts)):
            for j in range(i + 1, len(texts)):
                if overlap(texts[i][1], texts[j][1]):
                    problems.append(f"slide {n}: text boxes overlap -- "
                                    f"{texts[i][0]} and {texts[j][0]}")

    if a.preview:
        os.makedirs(a.preview, exist_ok=True)
        for n, slide in enumerate(prs.slides, 1):
            img = Image.new("RGB", (int(SW * PPI), int(SH * PPI)), bg_of(slide))
            dr = ImageDraw.Draw(img)
            for sh in slide.shapes:
                x, y, w, h = rect(sh)
                if None in (x, y, w, h):
                    continue
                box = [x * PPI, y * PPI, (x + w) * PPI, (y + h) * PPI]
                if sh.shape_type == 13:
                    try:
                        im = Image.open(sh.image.blob and __import__("io").BytesIO(
                            sh.image.blob)).convert("RGB")
                        im = im.resize((max(1, int(w * PPI)), max(1, int(h * PPI))))
                        img.paste(im, (int(x * PPI), int(y * PPI)))
                    except Exception:
                        dr.rectangle(box, outline="#999999")
                    continue
                fill = fill_of(sh)
                if fill:
                    dr.rounded_rectangle(box, radius=10, fill=fill)
                if not sh.has_text_frame or not sh.text_frame.text.strip():
                    continue
                runs = shape_runs(sh, want_color=True)
                th = sum(len(wrap(dr, t, font_at(pt, b), w * PPI)) * pt * PPI / 72.0 * ls
                         + sa * PPI / 72.0
                         for t, pt, b, ls, sa, _ in runs if pt)
                anchor = sh.text_frame.vertical_anchor
                cy = y * PPI + ((h * PPI - th) / 2 if anchor == MSO_ANCHOR.MIDDLE else 0)
                for text, pt, bold, ls, sa, col in runs:
                    if pt is None:
                        continue
                    fnt = font_at(pt, bold)
                    for line in wrap(dr, text, fnt, w * PPI):
                        tx = x * PPI
                        if sh.text_frame.paragraphs and fill:
                            tx = x * PPI + (w * PPI - dr.textlength(line, font=fnt)) / 2 \
                                 if anchor == MSO_ANCHOR.MIDDLE else tx
                        dr.text((tx, cy), line, font=fnt, fill=col or "#1F2933")
                        cy += pt * PPI / 72.0 * ls
                    cy += sa * PPI / 72.0
                if not fill:
                    dr.rectangle(box, outline="#C8CFD6")
            p = os.path.join(a.preview, f"slide{n:02d}.png")
            img.save(p)
        print(f"previews in {a.preview}/")

    if problems:
        print(f"\n{len(problems)} layout problem(s):")
        for p in problems:
            print("  -", p)
        return 1
    print("\nno layout problems found")
    return 0


if __name__ == "__main__":
    sys.exit(main())
