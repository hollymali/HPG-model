"""Figure 2. Stack the three existing heatmap PDFs in A, B, C order."""

from pathlib import Path

from pypdf import PdfReader, PdfWriter, Transformation

HERE = Path(__file__).resolve().parent
PANELS = (
    "lh_amplitude_joint_heatmaps_relative.pdf",
    "scn_minimum_rhythm_heatmap.pdf",
    "sleep_multiplier_rhythm_heatmap.pdf",
)


def main():
    # Rebuilding the layout does not require rerunning any simulation.
    pages = [PdfReader(HERE / name).pages[0] for name in PANELS]
    width = float(pages[0].mediabox.width)
    scales = [width / float(page.mediabox.width) for page in pages]
    heights = [scale * float(page.mediabox.height) for page, scale in zip(pages, scales)]

    # PDF coordinates start at the bottom left. Work downward from the top edge.
    writer = PdfWriter()
    top = sum(heights)
    sheet = writer.add_blank_page(width=width, height=top)
    for page, scale, height in zip(pages, scales, heights):
        top -= height
        placement = Transformation().scale(scale).translate(ty=top)
        sheet.merge_transformed_page(page, placement)

    writer.write(HERE / "figure2.pdf")


if __name__ == "__main__":
    main()
