"""Exports figures at BMC sizes: 170 mm final width, cropped margins, embedded fonts."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

W_IN = 170 / 25.4
PAD = 0.01
OUT = "/home/thiagomafra/projetos/asf/capixaba/versao_final/figuras_bmc"
plt.rcParams.update({"pdf.fonttype": 42, "font.family": "Liberation Sans"})


def save(build, name, width=W_IN):
    """build(w) returns a Figure drawn for width w; adjusts w until the cropped figure measures `width`."""
    w = width
    for _ in range(10):
        fig = build(w)
        fig.canvas.draw()
        got = fig.get_tightbbox(fig.canvas.get_renderer()).width + 2 * PAD
        if abs(got - width) < 0.008:
            break
        plt.close(fig)
        w *= width / got
    kw = dict(bbox_inches="tight", pad_inches=PAD, facecolor="white")
    fig.savefig(f"{OUT}/{name}.pdf", **kw)
    fig.savefig(f"{OUT}/{name}.png", dpi=600, **kw)
    sizes = [t.get_fontsize() for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text().strip()]
    bb = fig.get_tightbbox(fig.canvas.get_renderer())
    print(f"{name}: {(bb.width + 2 * PAD) * 25.4:.1f} x {(bb.height + 2 * PAD) * 25.4:.1f} mm, menor fonte {min(sizes):.1f} pt")
    plt.close(fig)
