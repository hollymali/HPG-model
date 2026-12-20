"""Draw the HPG feedback diagram directly as a one-page vector PDF."""

from math import atan2, degrees
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

HERE = Path(__file__).resolve().parent
INK = HexColor("#121926")
GREEN = HexColor("#419c23")
RED = HexColor("#d31d40")


def box(page, x, y, width, height, fill, lines, size=16):
    """Place a rounded model component with centered text, using points from the top left."""
    page.setLineWidth(1)
    page.setStrokeColor(HexColor("#8596ab"))
    page.setFillColor(HexColor(fill))
    page.roundRect(x, y, width, height, 17, fill=1)
    page.setFillColor(INK)
    page.setFont("Helvetica-Bold", size)
    for row, text in enumerate(lines):
        # The first line can be left empty to make room for a symbol.
        baseline = y + height / 2 + size // 3 + 19 * (row - (len(lines) - 1) / 2)
        page.drawCentredString(x + width / 2, baseline, text)


def arrow(page, color, start, *segments, sign=None):
    """Draw a connection. Pairs are endpoints, six coordinates define a cubic curve."""
    page.setStrokeColor(color)
    page.setLineWidth(2.5)
    path = page.beginPath()
    path.moveTo(*start)
    x, y = start
    for segment in segments:
        if len(segment) == 2:
            previous_x, previous_y = x, y
            path.lineTo(*segment)
        else:
            previous_x, previous_y = segment[2:4]
            path.curveTo(*segment)
        x, y = segment[-2:]
    page.drawPath(path)

    # Orient the arrowhead along the final straight line or curve tangent.
    page.saveState()
    page.translate(x, y)
    page.rotate(degrees(atan2(y - previous_y, x - previous_x)))
    page.setFillColor(color)
    head = page.beginPath()
    head.moveTo(0, 0)
    head.lineTo(-12, 6)
    head.lineTo(-12, -6)
    head.close()
    page.drawPath(head, stroke=0, fill=1)
    page.restoreState()

    # Where indicated, a circled sign also conveys the effect without relying on color.
    if sign is not None:
        x, y = sign
        page.setLineWidth(1.7)
        page.setFillColorRGB(1, 1, 1)
        page.circle(x, y, 9, fill=1)
        page.setFillColor(color)
        page.setFont("Helvetica-Bold", 16)
        page.drawCentredString(x, y + 5, "+" if color == GREEN else "−")


def main():
    page = Canvas(str(HERE / "HPG_feedback.pdf"), pagesize=(750, 470), bottomup=0, invariant=1)
    page.setTitle("HPG Model")

    # Circadian and sleep inputs feed the central hormone pathway.
    box(page, 105, 14, 540, 48, "#c9dff6", ["HPG Model"], size=24)
    box(page, 25, 99, 151, 97, "#e6e3fb", ["", "SCN", "circadian drive", "peaks at night"])
    box(page, 25, 244, 151, 94, "#d5ecfc", ["z Z", "Sleep-related", "pulse slowing"])
    box(page, 214, 195, 104, 58, "#edd6f4", ["N: KNDy"])
    box(page, 394, 195, 77, 58, "#d5ecfc", ["GnRH"])
    box(page, 506, 195, 74, 58, "#d5ecfc", ["LH"])
    box(page, 635, 195, 107, 58, "#ffdae5", ["E2", "(estradiol)"])
    box(page, 475, 314, 150, 75, "#def3d8", ["R: ovarian", "sensitivity", "to LH"])

    # Draw the moon as two overlapping discs so no special symbol font is needed.
    page.circle(97, 117, 8, fill=1, stroke=0)
    page.setFillColor(HexColor("#e6e3fb"))
    page.circle(101, 114, 7, fill=1, stroke=0)
    page.setFillColor(INK)
    page.circle(112, 115, 1.7, fill=1, stroke=0)

    # N shortens the pulse period and increases the pulse amplitude.
    arrow(
        page, GREEN, (176, 146), (193.3333, 148.6667, 208.6667, 165.6667, 222, 197), sign=(204, 150)
    )
    arrow(page, GREEN, (176, 294), (192, 288.6667, 207, 274.3333, 221, 251), sign=(206, 292))
    arrow(page, RED, (318, 210), (394, 210), sign=(330, 191))
    arrow(page, GREEN, (318, 238), (394, 238), sign=(330, 260))
    arrow(page, GREEN, (471, 224), (506, 224), sign=(488, 203))
    arrow(page, GREEN, (580, 224), (635, 224))

    # E2 feeds back to N. LH also reduces ovarian responsiveness, which recovers over time.
    arrow(
        page,
        RED,
        (686, 195),
        (686, 159),
        (686, 132.3333, 672.6667, 119, 646, 119),
        (306, 119),
        (279.3333, 119, 266, 132.3333, 266, 159),
        (266, 195),
        sign=(468, 105),
    )
    arrow(page, RED, (530, 253), (530, 314), sign=(548, 280))
    arrow(page, GREEN, (625, 348), (669.6667, 342.6667, 692, 311, 692, 253), sign=(667, 315))
    arrow(
        page,
        GREEN,
        (576, 389),
        (585.3333, 404.3333, 576.6667, 412.6667, 550, 414),
        (523.3333, 412.6667, 514.6667, 404.3333, 524, 389),
    )
    page.setFillColor(INK)
    page.setFont("Helvetica-Oblique", 13)
    page.drawCentredString(364, 195, "period")
    page.drawCentredString(373, 265, "amplitude")
    page.drawCentredString(610, 284, "desensitization")
    page.drawCentredString(550, 433, "resensitization")

    # Repeat the three arrow types in the key.
    box(page, 28, 355, 260, 100, "#fafafa", [])
    arrow(page, GREEN, (40, 376), (75, 376), sign=(88, 376))
    arrow(page, RED, (40, 404), (75, 404), sign=(88, 404))
    arrow(page, GREEN, (76, 429), (90, 446, 37, 447, 46, 427), (48, 421, 54, 421, 65, 423))
    page.setFillColor(INK)
    page.setFont("Helvetica", 12)
    page.drawString(105, 380, "Positive (stimulatory) effect")
    page.drawString(105, 408, "Negative (inhibitory) effect")
    page.drawString(105, 437, "Resensitization")
    page.save()


if __name__ == "__main__":
    main()
