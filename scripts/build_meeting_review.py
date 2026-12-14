"""Render the local meeting handout with ReportLab after checking the archived totals."""

from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import letter
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from check_report_counts import ROOT, checked, counts


def build():
    result = counts()
    lists = result["lists"]
    difference = lists["model"][0] - lists["nearest"][0]
    minimum = result["minimum_difference"]
    shared, model, similar = (result[key] for key in ("shared", "model_only", "similarity_only"))
    checked(difference == 2 and minimum == 3 and all(n == 24 for _, n in lists.values()),
            "Review the text against the updated archive before publishing")
    output = ROOT / "output/pdf/proteinwork_review_2026_12_20.pdf"
    output.parent.mkdir(exist_ok=True, parents=True)
    for alias, file in (("Display", "georgia"), ("Body", "segoeui"), ("Bold", "seguisb")):
        pdfmetrics.registerFont(TTFont(alias, "C:/Windows/Fonts/" + file + ".ttf"))
    page = Canvas(str(output), pagesize=letter)
    page.setTitle("ProteinWork Review | Reading the archived results")
    page.setAuthor("ProteinWork")
    ink, muted, teal, rust = "#142F32", "#425D60", "#006B59", "#974527"
    faint, line = "#E7EFEB", "#C6D3CE"

    def text(x, y, value, size=11.5, font="Body", color=ink, right=False):
        width = pdfmetrics.stringWidth(value, font, size)
        checked((x - width if right else 612 - x - width) >= 38, f"Text outside margins {value}")
        page.setFont(font, size)
        page.setFillColor(HexColor(color))
        draw = page.drawRightString if right else page.drawString
        draw(x, 792 - y, value)

    def rect(x, y, width, height, color):
        page.setFillColor(HexColor(color))
        page.rect(x, 792 - y - height, width, height, fill=1, stroke=0)

    text(44, 47, "ProteinWork Review", 16, "Display")
    text(568, 47, "LAB MEETING DRAFT    /    DECEMBER 20, 2026", 9.2, "Bold", teal, True)
    rect(44, 60, 524, 1.4, ink)
    text(44, 93, "CHORISMATE MUTASE     /     PUBLISHED GROWTH RESULTS", 9.6, "Bold", teal)
    text(43, 135, "Two more positives. We needed three.", 28.3, "Display")
    text(44, 163, "Automatic ranking stays off. The model fell one positive short of the minimum")
    text(44, 179, "difference we agreed on before comparing it with the similarity method.")
    text(44, 219, "What the measurements show", 17, "Display")
    text(44, 240, f"The three lists each draw 24 sequences from the same group of {result['population']} with published results.", color=muted)
    text(44, 268, "METHOD", 9, "Bold", muted)
    text(189, 268, "FILLED MARKS SHOW GROWTH", 9, "Bold", muted)
    text(568, 268, "POSITIVE", 9, "Bold", muted, True)
    for i, (key, title) in enumerate((("model", "Model"), ("nearest", "Similarity"), ("random", "One random draw"))):
        y = 295 + i * 33
        yes, total = lists[key]
        text(44, y, title, 11.7, "Bold")
        for j in range(total):
            rect(189 + j * 12.3, y - 11, 9.3, 13, teal if j < yes else "#DEE7E2")
        text(568, y, f"{yes} of {total}", 12.2, "Bold", ink, True)
    text(44, 388, f"The {result['entries']} list entries cover {result['unique']} distinct sequences. Each mark represents one entry.", 10.6, color=muted)
    text(44, 404, "A positive means growth under the published conditions. Enzyme speed was not measured here.", 10.6, color=muted)
    rect(44, 424, 524, 1, line)
    text(44, 457, "Where the difference came from", 17, "Display")
    text(44, 481, f"The model and similarity lists shared {shared[1]} sequences. Of those, {shared[0]} supported growth.")
    text(44, 498, "That leaves seven entries on each list that explain the entire difference.")
    rect(44, 518, 524, 52, faint)
    for x, label, pair in ((60, "Only on the model list", model), (317, "Only on the similarity list", similar)):
        text(x, 539, label, 10.2, "Bold", muted)
        text(x, 558, f"{pair[0]} of {pair[1]} supported growth", 12.5, "Bold", teal)
    rect(301, 527, 1, 34, line)
    text(44, 608, "Still awaiting measurements", 17, "Display")
    text(44, 636, f"{result['pending']} pending", 12, "Bold", rust)
    text(153, 636, "A separate comparison has no growth results yet. None of those", 11.4)
    text(153, 652, "entries contributed to the counts above.", 11.4)
    text(44, 680, f"{result['blank']} blank ranks", 12, "Bold", rust)
    text(153, 680, "The model had never seen these gap patterns in training. It left", 11.4)
    text(153, 696, "the ranks blank. Growth is unknown for all eight sequences.", 11.4)
    rect(44, 720, 524, 1, ink)
    text(44, 740, "Source   Published growth labels and the archived comparison lists, P1 holdout.", 9.4, "Bold", muted)
    text(44, 754, "The counts were checked against the saved records. No new measurements were collected.", 9.4, color=muted)
    page.showPage()
    page.save()
    print(output)


if __name__ == "__main__":
    build()
