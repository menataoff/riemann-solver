"""Добавляет части 6 и 7 к уже сверстанным первым 30 страницам отчёта."""

import re
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties, findfont
from PIL import Image, ImageFont
from pypdf import PdfReader, PdfWriter


ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "docs/Группа_04_hw15a.pdf"
SOURCES = [ROOT / "docs/hw15a_part6.md", ROOT / "docs/hw15a_part7.md"]
BASE_PAGES = 30
WIDTH, HEIGHT = 595.28, 841.89
LEFT, RIGHT, TOP, BOTTOM = 47, 47, 60, 785
# Первая часть PDF была свёрстана до появления этого сборщика. В ней графики
# частей 2 и 3 — растровые объекты, обрезанные сверху при вёрстке страницы.
# Обновляем их из тех же PNG, которые показаны в docs/figures.
EARLIER_FIGURES = {
    **{number + 2: ROOT / f"docs/figures/hw15a_part2/toro_{number}.png"
       for number in range(1, 6)},
    10: ROOT / "docs/figures/hw15a_part3/diagnostics.png",
    11: ROOT / "docs/figures/hw15a_part3/density_godunov.png",
    12: ROOT / "docs/figures/hw15a_part3/density_gk.png",
    13: ROOT / "docs/figures/hw15a_part3/density_gkr.png",
}
DETAIL_FIGURES = [
    (f"Торо {number}: увеличенные участки",
     ROOT / f"docs/figures/hw15a_part2/toro_{number}_detail.png")
    for number in range(1, 6)
] + [
    (f"{name}: индивидуальные пределы CFL, увеличенные участки",
     ROOT / f"docs/figures/hw15a_part3/density_{scheme}_detail.png")
    for scheme, name in (("godunov", "Годунов"), ("gk", "ГК"), ("gkr", "ГКР"))
]


def plain(value):
    value = re.sub(r"\[([^]]+)\]\([^)]+\)", r"\1", value)
    return value.replace("**", "").replace("`", "")


def font(size):
    path = findfont(FontProperties(family="DejaVu Sans"))
    return ImageFont.truetype(path, round(size * 4))


def wrap(value, size, width):
    measure = font(size)
    lines, line = [], ""
    for word in value.split():
        candidate = f"{line} {word}" if line else word
        if measure.getlength(candidate) / 4 <= width or not line:
            line = candidate
        else:
            lines.append(line)
            line = word
    if line:
        lines.append(line)
    return lines


def blocks(path):
    paragraph = []
    table = []
    for raw in path.read_text(encoding="utf-8").splitlines() + [""]:
        line = raw.strip()
        special = not line or line.startswith("#") or line.startswith("![") or line.startswith("|")
        if special and paragraph:
            yield "paragraph", plain(" ".join(paragraph))
            paragraph = []
        if not line.startswith("|") and table:
            yield "table", table
            table = []
        if not line:
            continue
        if line.startswith("|"):
            if not re.fullmatch(r"[| :\-]+", line):
                table.append([plain(cell.strip()) for cell in line.strip("|").split("|")])
        elif line.startswith("!["):
            match = re.match(r"!\[([^]]*)\]\(([^)]+)\)", line)
            if match:
                yield "image", (match.group(1), path.parent / match.group(2))
        elif line.startswith("#"):
            yield "heading", (len(line) - len(line.lstrip("#")), plain(line.lstrip("# ")))
        elif line.startswith("- "):
            yield "paragraph", "• " + plain(line[2:])
        else:
            paragraph.append(line)


class Pages:
    def __init__(self, pdf):
        self.pdf = pdf
        self.fig = None
        self.number = BASE_PAGES
        self.y = TOP

    def new(self):
        if self.fig is not None:
            self.pdf.savefig(self.fig)
            plt.close(self.fig)
        self.number += 1
        self.fig = plt.figure(figsize=(WIDTH / 72, HEIGHT / 72))
        self.fig.text(LEFT / WIDTH, 1 - 27 / HEIGHT,
                      "Разностные схемы · домашнее задание к §15а", fontsize=7.5,
                      color="#555555", va="top")
        self.fig.text(1 - RIGHT / WIDTH, 1 - 27 / HEIGHT,
                      "Группа 04", fontsize=7.5, color="#555555", ha="right", va="top")
        self.fig.text(.5, 1 - 817 / HEIGHT, str(self.number), fontsize=8,
                      ha="center", va="top")
        self.y = TOP

    def space(self, height):
        if self.fig is None or self.y + height > BOTTOM:
            self.new()

    def line(self, value, size=9.0, height=13, bold=False, indent=0):
        self.space(height)
        self.fig.text((LEFT + indent) / WIDTH, 1 - self.y / HEIGHT, value,
                      fontsize=size, fontweight="bold" if bold else "normal",
                      fontfamily="DejaVu Sans", va="top")
        self.y += height

    def paragraph(self, value, size=9.0, indent=0, gap=7):
        lines = wrap(value, size, WIDTH - LEFT - RIGHT - indent)
        self.space(min(len(lines) * 13 + gap, BOTTOM - TOP))
        for line in lines:
            self.line(line, size=size, indent=indent)
        self.y += gap

    def heading(self, level, title):
        if level == 1 and self.fig is not None:
            self.new()
        size = {1: 15, 2: 11.5, 3: 10}.get(level, 10)
        self.space(60)
        self.y += 8
        for line in wrap(title, size, WIDTH - LEFT - RIGHT):
            self.line(line, size=size, height=size + 6, bold=True)
        self.y += 6

    def picture(self, title, path):
        with Image.open(path) as bitmap:
            ratio = bitmap.height / bitmap.width
            width = WIDTH - LEFT - RIGHT
            height = min(width * ratio, 210)
            self.space(height + 27)
            axes = self.fig.add_axes([LEFT / WIDTH, 1 - (self.y + height) / HEIGHT,
                                     width / WIDTH, height / HEIGHT])
            axes.imshow(bitmap)
            axes.axis("off")
        self.y += height + 4
        self.paragraph(title, size=8, gap=8)

    def table(self, rows):
        if len(rows) < 2:
            return
        headers = rows[0]
        for index, row in enumerate(rows[1:], 1):
            self.space(45)
            self.paragraph(f"{index}. {row[0]}", size=9, gap=2)
            for label, value in zip(headers[1:], row[1:]):
                self.paragraph(f"{label}: {value}", size=8.5, indent=10, gap=3)
            self.y += 5

    def finish(self):
        if self.fig is not None:
            self.pdf.savefig(self.fig)
            plt.close(self.fig)


def main():
    source = PdfReader(str(REPORT))
    if len(source.pages) < BASE_PAGES or "5.4." not in source.pages[BASE_PAGES - 1].extract_text():
        raise RuntimeError("Исходный PDF не содержит ожидаемые части 1–5 на первых 30 страницах")
    plt.rcParams["pdf.fonttype"] = 42
    with tempfile.TemporaryDirectory(prefix="hw15a_report_") as directory:
        extra = Path(directory) / "extra.pdf"
        with PdfPages(extra) as pdf:
            pages = Pages(pdf)
            pages.heading(1, "Увеличенные участки частей 2 и 3")
            pages.paragraph("Основные профили показаны в частях 2 и 3. Здесь отдельно приведены "
                            "участки с узкими фронтами, следами и колебаниями.")
            for title, path in DETAIL_FIGURES:
                pages.picture(title, path)
            for path in SOURCES:
                for kind, value in blocks(path):
                    if kind == "heading":
                        pages.heading(*value)
                    elif kind == "paragraph":
                        pages.paragraph(value)
                    elif kind == "image":
                        pages.picture(*value)
                    elif kind == "table":
                        pages.table(value)
            pages.finish()
        writer = PdfWriter()
        for page in source.pages[:BASE_PAGES]:
            writer.add_page(page)
        for page_index, path in EARLIER_FIGURES.items():
            images = writer.pages[page_index].images
            if len(images) != 1:
                raise RuntimeError(f"На странице {page_index + 1} ожидался один график")
            target = images[0]
            with Image.open(path) as source_image:
                width, height = target.image.size
                if source_image.width != width or source_image.height < height:
                    raise RuntimeError(f"Размер {path} не совпадает с макетом PDF")
                # В исходной вёрстке обрезана верхняя полоса PNG: сохраняем
                # ту же область, чтобы положение графика на странице не менялось.
                cropped = source_image.convert("RGB").crop(
                    (0, source_image.height - height, width, source_image.height))
                target.replace(cropped, quality=100, subsampling=0)
        for page in PdfReader(str(extra)).pages:
            writer.add_page(page)
        writer.add_metadata({"/Title": "Группа 04: схемы Годунова, ГК и ГКР",
                             "/Subject": "Домашнее задание к §15а, части 1–7"})
        revised = Path(directory) / "report.pdf"
        with revised.open("wb") as file:
            writer.write(file)
        REPORT.write_bytes(revised.read_bytes())
        print(f"Собран отчёт: {REPORT}, страниц: {len(writer.pages)}")


if __name__ == "__main__":
    main()
