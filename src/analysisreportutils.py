from __future__ import print_function
from __future__ import division
import io
import textwrap
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

# NOV2026: PDF reports of CIFcurator_analysis.py, built with matplotlib only (no extra dependency).
# Reports are PDF, not Markdown, because many users do not know how to open .md files.

PAGE = (8.27, 11.69)        # A4, inches
INK, MUTED, WARN = '#0b0b0b', '#52514e', '#b3261e'


class Report(object):
    """
    A PDF report made of text pages, tables and figures.

    Usage
    -----
    rep = Report('report.pdf', 'CIFcurator analysis: common')
    rep.text_page('Run', ['line 1', 'line 2'], warnings=['...'])
    rep.table_page('Rigid bodies', ['body', 'size'], [['1', '87']])
    rep.figure(fig)
    rep.close()
    """

    def __init__(self, path, title):
        self.path = path
        self.title = title
        self.pdf = PdfPages(path)
        self.pdf.infodict()['Title'] = title
        self.pdf.infodict()['Creator'] = 'CIFcurator'

    def _new_page(self, heading):
        fig = plt.figure(figsize=PAGE)
        fig.text(0.07, 0.955, self.title, fontsize=9, color=MUTED)
        fig.text(0.07, 0.925, heading, fontsize=15, color=INK, weight='bold')
        return fig

    def text_page(self, heading, lines, warnings=(), width=95):
        """
        One or more pages of text. Lines starting with '## ' are sub-headings; long lines are wrapped.
        Warnings are printed first, in red.
        """
        out = []
        for w in warnings:
            for k, part in enumerate(textwrap.wrap('WARNING: ' + w, width) or ['']):
                out.append(('warn', ('   ' if k else '') + part))
        if warnings:
            out.append(('text', ''))
        for line in lines:
            if line.startswith('## '):
                out.append(('head', line[3:]))
                continue
            for k, part in enumerate(textwrap.wrap(line, width, subsequent_indent='   ') or ['']):
                out.append(('text', part))
        per_page = 62
        for start in range(0, max(1, len(out)), per_page):
            fig = self._new_page(heading if start == 0 else heading + ' (continued)')
            y = 0.89
            for kind, s in out[start:start + per_page]:
                style = {'warn': dict(color=WARN, fontsize=8.5), 'head': dict(color=INK, fontsize=10.5, weight='bold'),
                         'text': dict(color=INK, fontsize=8.5)}[kind]
                fig.text(0.07, y, s, family='monospace' if kind == 'text' else None, **style)
                y -= 0.0135
            self.pdf.savefig(fig)
            plt.close(fig)

    def section_page(self, heading, lines, width=95):
        """
        A page that opens a section: heading, then text (lines starting with '## ' are sub-headings), with the rest
        of the page left for figures. Returns the figure and the height (figure coordinates) where the text ends;
        draw the figures below it and call save(fig).
        """
        fig = self._new_page(heading)
        y = 0.89
        for line in lines:
            if line.startswith('## '):
                fig.text(0.07, y, line[3:], color=INK, fontsize=10.5, weight='bold')
                y -= 0.0155
                continue
            for part in textwrap.wrap(line, width, subsequent_indent='   ' if line.startswith('  ') else '') or ['']:
                fig.text(0.07, y, part, color=INK, fontsize=8.5)
                y -= 0.0135
        return fig, y

    def save(self, fig):
        """Adds a page made with section_page."""
        self.pdf.savefig(fig)
        plt.close(fig)

    def table_page(self, heading, header, rows, note=None, col_widths=None, rows_per_page=45):
        """A table (header + rows of strings), split over pages if needed, with an optional note above it."""
        rows = [[str(v) for v in r] for r in rows] or [['(none)'] + [''] * (len(header) - 1)]
        for start in range(0, len(rows), rows_per_page):
            fig = self._new_page(heading if start == 0 else heading + ' (continued)')
            top = 0.90
            if note and start == 0:
                wrapped = textwrap.wrap(note, 105)
                for k, s in enumerate(wrapped):
                    fig.text(0.07, top - 0.014 * k, s, fontsize=8.5, color=MUTED)
                top -= 0.014 * len(wrapped) + 0.01
            chunk = rows[start:start + rows_per_page]
            height = min(top - 0.05, 0.0175 * (len(chunk) + 1))
            ax = fig.add_axes([0.07, top - height, 0.86, height])
            ax.axis('off')
            tab = ax.table(cellText=chunk, colLabels=header, loc='upper left', cellLoc='left', colLoc='left',
                           colWidths=col_widths)
            tab.auto_set_font_size(False)
            tab.set_fontsize(7.5)
            tab.scale(1, 1.0)
            for (r, c), cell in tab.get_celld().items():
                cell.set_edgecolor('#d9d8d3')
                if r == 0:
                    cell.set_text_props(weight='bold')
                    cell.set_facecolor('#eeede8')
            self.pdf.savefig(fig)
            plt.close(fig)

    def figure(self, fig, caption=None, heading=None):
        """
        Adds a matplotlib figure as a page (with an optional caption at the bottom) and closes it.

        Every page of the report is A4. A figure of another size is drawn (as an image, 300 dpi) on an A4 page,
        under the report title and an optional heading, scaled to fit the page.
        """
        if caption:
            fig.text(0.01, 0.005, '\n'.join(textwrap.wrap(caption, 150)), fontsize=8, color=MUTED, va='bottom')
            fig.subplots_adjust(bottom=max(fig.subplotpars.bottom, 0.12))
        w, h = fig.get_size_inches()
        if abs(w - PAGE[0]) < 0.01 and abs(h - PAGE[1]) < 0.01:
            self.pdf.savefig(fig)
            plt.close(fig)
            return
        top = 0.90 if heading else 0.93
        scale = min(0.86 * PAGE[0] / w, (top - 0.04) * PAGE[1] / h)      # size on the page / size of the figure
        buf = io.BytesIO()
        fig.savefig(buf, format='png', dpi=300 * scale, facecolor='white')   # 300 dpi once on the page
        plt.close(fig)
        buf.seek(0)
        img = plt.imread(buf)
        page = self._new_page(heading or '')
        fw, fh = w * scale / PAGE[0], h * scale / PAGE[1]
        ax = page.add_axes([0.07 + (0.86 - fw) / 2, top - fh, fw, fh])
        # DEC2026: 'none' keeps the 300 dpi PNG as it is; any other interpolation resamples it to the page dpi (~100)
        ax.imshow(img, interpolation='none')
        ax.axis('off')
        self.pdf.savefig(page)
        plt.close(page)

    def close(self):
        self.pdf.close()
        print('Report written to {0}'.format(self.path))
