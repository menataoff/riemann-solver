"""Обновляет рисунки 1–9 и вставляет явные ответы в отчет.pdf."""

import re
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from pypdf import PdfReader, PdfWriter
from pypdf.generic import NameObject, NumberObject
from PIL import Image

from build_hw15a_report import Pages, blocks, WIDTH, HEIGHT, LEFT, RIGHT, TOP


ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "отчет.pdf"
ANSWERS = ROOT / "docs/hw15a_explicit_answers.md"
ORIGINAL_PAGE_COUNT = 43
ANSWER_MARKER = NameObject("/HW15AAnswerPart")

# Номера здесь начинаются с нуля и относятся к исходным 43 страницам.
FIGURES = {
    **{number + 1: ROOT / f"docs/figures/hw15a_part2/toro_{number}.png"
       for number in range(1, 6)},
    8: ROOT / "docs/figures/hw15a_part3/density_godunov.png",
    9: ROOT / "docs/figures/hw15a_part3/density_gk.png",
    10: ROOT / "docs/figures/hw15a_part3/density_gkr.png",
    11: ROOT / "docs/figures/hw15a_part3/diagnostics.png",
}
ANSWER_AFTER = {1: 1, 6: 2, 11: 3, 17: 4, 20: 5, 36: 6, 37: 7}


class AnswerPages(Pages):
    def __init__(self, pdf, part):
        super().__init__(pdf)
        self.part = part

    def new(self):
        if self.fig is not None:
            self.pdf.savefig(self.fig)
            plt.close(self.fig)
        self.fig = plt.figure(figsize=(WIDTH / 72, HEIGHT / 72))
        self.fig.text(LEFT / WIDTH, 1 - 27 / HEIGHT,
                      f"Ответы на вопросы · часть {self.part}", fontsize=8,
                      color="#555555", va="top")
        self.fig.text(1 - RIGHT / WIDTH, 1 - 27 / HEIGHT,
                      "Группа 04", fontsize=8, color="#555555", ha="right", va="top")
        self.y = TOP


def answer_sections():
    source = ANSWERS.read_text(encoding="utf-8")
    pieces = re.split(r"(?=^# Ответы к части [1-7]\s*$)", source, flags=re.MULTILINE)
    result = {}
    for piece in pieces:
        if not piece.strip():
            continue
        match = re.match(r"# Ответы к части ([1-7])", piece)
        if not match:
            raise RuntimeError("Ожидался заголовок «Ответы к части N»")
        result[int(match.group(1))] = piece
    if set(result) != set(range(1, 8)):
        raise RuntimeError("Нужны ответы ко всем семи частям")
    return result


def make_answer_pdfs(directory):
    result = {}
    plt.rcParams["pdf.fonttype"] = 42
    for part, source in answer_sections().items():
        markdown = directory / f"part_{part}.md"
        markdown.write_text(source, encoding="utf-8")
        path = directory / f"part_{part}.pdf"
        with PdfPages(path) as pdf:
            pages = AnswerPages(pdf, part)
            for kind, value in blocks(markdown):
                if kind == "heading":
                    pages.heading(*value)
                elif kind == "paragraph":
                    pages.paragraph(value)
                elif kind == "table":
                    pages.table(value)
                elif kind == "image":
                    pages.picture(*value)
            pages.finish()
        result[part] = PdfReader(str(path))
    return result


def main():
    source = PdfReader(str(REPORT))
    original = [page for page in source.pages if ANSWER_MARKER not in page]
    if len(original) != ORIGINAL_PAGE_COUNT:
        raise RuntimeError("Ожидались 43 исходные страницы; ответы не добавлены")
    if "Рис. 1." not in original[2].extract_text() or "Рис. 9." not in original[11].extract_text():
        raise RuntimeError("Рисунки 1–9 находятся не на ожидаемых страницах")

    with tempfile.TemporaryDirectory(prefix="hw15a_otchet_", dir=ROOT) as temp:
        directory = Path(temp)
        answers = make_answer_pdfs(directory)
        writer = PdfWriter()
        for index, page in enumerate(original):
            added = writer.add_page(page)
            if index in FIGURES:
                path = FIGURES[index]
                images = added.images
                if len(images) != 1:
                    raise RuntimeError(f"На исходной странице {index + 1} ожидался один рисунок")
                with Image.open(path) as figure:
                    target = images[0]
                    if figure.size != target.image.size:
                        raise RuntimeError(f"Размер {path} не совпадает с рисунком PDF")
                    target.replace(figure.convert("RGB"), quality=100, subsampling=0)
            if index in ANSWER_AFTER:
                part = ANSWER_AFTER[index]
                writer.add_outline_item(title=f"Ответы к части {part}",
                                        page_number=len(writer.pages))
                for answer in answers[part].pages:
                    inserted = writer.add_page(answer)
                    inserted[ANSWER_MARKER] = NumberObject(part)

        writer.add_metadata({"/Title": "Отчёт по домашнему заданию к §15а",
                             "/Subject": "Группа 04; ответы на вопросы частей 1–7"})
        revised = directory / "revised.pdf"
        with revised.open("wb") as file:
            writer.write(file)
        revised.replace(REPORT)
        print(f"Обновлён {REPORT}: {len(writer.pages)} страниц, 9 новых рисунков")


if __name__ == "__main__":
    main()
