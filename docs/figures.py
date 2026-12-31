"""
Figures of the website made from the released files. Run it from the root of the repository:
    python docs/figures.py [folder]
The folder contains psf_growth_curves_all.npz (output of curves.py) and output_catalogue/f200w.cat (fit
statistics); without it only the gallery and the logo are made.
"""
import sys

import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.table import Table
from matplotlib.colors import AsinhNorm

IMAGES = "docs/assets/images/"
NORM = AsinhNorm(2e-6, 0, 0.1)
GALLERY = [("HST", "f606w"), ("HST", "f814w"), ("HST", "f160w"), ("NIRCam", "f090w"),
           ("NIRCam", "f115w"), ("NIRCam", "f200w"), ("NIRCam", "f277w"), ("NIRCam", "f444w")]
PANELS = {
    "HST": ["f275w", "f336w", "f350lp", "f435w", "f475w", "f606w", "f775w", "f814w", "f850lp",
            "f105w", "f110w", "f125w", "f140w", "f160w"],
    "NIRCam wide": ["f070w", "f090w", "f115w", "f150w", "f200w", "f277w", "f356w", "f444w"],
    "NIRCam medium": ["f140m", "f162m", "f182m", "f210m", "f250m", "f300m", "f335m", "f360m",
                      "f410m", "f430m", "f460m", "f480m"],
}


def load(name):
    return fits.getdata(f"ePSFs/{name}_angle_0.fits")


def gallery():
    # The labels are inside the images, so one file works on light and dark pages
    fig, axes = plt.subplots(2, 4, figsize=(8, 4), gridspec_kw=dict(wspace=0.02, hspace=0.02))
    fig.subplots_adjust(0, 0, 1, 1)
    for ax, (camera, name) in zip(axes.flat, GALLERY):
        ax.imshow(load(name), norm=NORM, cmap="magma", origin="lower")
        ax.text(0.04, 0.95, f"{camera} {name.upper()}", color="white", fontsize=9, va="top", transform=ax.transAxes)
        ax.axis("off")
    axes[0, 0].plot([70, 95], [7, 7], color="white", lw=1.5)  # 25 pixels of 0.04"
    axes[0, 0].text(82.5, 10, '1"', color="white", fontsize=9, ha="center")
    fig.savefig(IMAGES + "hst-jwst-epsf-gallery.png", dpi=200, transparent=True)
    plt.close(fig)


def logo():
    # The whole F115W ePSF, binned 3x3, with the wings fading to black
    psf = load("f115w")[1:100, 1:100].reshape(33, 3, 33, 3).mean((1, 3))
    image = plt.cm.magma(AsinhNorm(2e-5, 0, 0.03)(psf))
    plt.imsave(IMAGES + "logo.png", np.kron(image, np.ones((4, 4, 1))), origin="lower")


def page_style(dark):
    text = "#dddddd" if dark else "#222222"
    return {"font.family": "serif", "mathtext.fontset": "stix", "font.size": 10, "text.color": text,
            "axes.edgecolor": text, "axes.labelcolor": text, "xtick.color": text, "ytick.color": text,
            "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
            "axes.facecolor": "none", "legend.frameon": False}


def fit_statistics(path, dark):
    stars = Table.read(path, format="ascii")
    text = "#dddddd" if dark else "#222222"
    with plt.rc_context(page_style(dark)):
        fig, axes = plt.subplots(1, 2, figsize=(8, 3.2), gridspec_kw=dict(wspace=0.28))
        for ax, column in zip(axes, ("q", "C")):
            ax.plot(stars["mag"], stars[column], ".", color=text, ms=3, alpha=0.35, mew=0, rasterized=True)
            ax.set(xlim=(19, 29), xlabel="F200W magnitude", ylabel=f"${column}$")
        axes[0].set_ylim(0, 0.4)
        axes[1].set_ylim(-0.05, 0.05)
        axes[1].axhline(0, color="#d9822b", lw=1)
        fig.savefig(IMAGES + f"epsf-fit-quality-sharpness{'-dark' if dark else ''}.png", dpi=200,
                    bbox_inches="tight", transparent=True)
        plt.close(fig)


def growth_curves(path, dark):
    data = np.load(path)
    r = data["radii_arcsec"]
    text = "#dddddd" if dark else "#222222"
    with plt.rc_context(page_style(dark)):
        fig, axes = plt.subplots(2, 3, figsize=(8, 5.5), sharex=True, sharey="row",
                                 gridspec_kw=dict(wspace=0, hspace=0))
        for (top, bottom), (title, filters) in zip(axes.T, PANELS.items()):
            colors = plt.cm.turbo(np.linspace(0.12 if dark else 0, 0.92 if dark else 1, len(filters)))
            for name, color in zip(filters, colors):
                for ax, kind in [(top, "original"), (bottom, "convolved")]:
                    ax.plot(r, data[f"{name}_{kind}"] / data[f"f480m_{kind}"], color=color, lw=1.4, alpha=0.85,
                            label=name.upper())
            top.set_title(title, fontsize=10)
            top.legend(loc="upper right", ncol=2, fontsize=7)
            for ax in (top, bottom):
                ax.axhline(1, color=text, lw=0.8, zorder=0)
                for radius in (0.16, 0.70):
                    ax.axvline(radius, color="gray", ls=":", lw=0.8)
            for radius in (0.16, 0.70):
                bottom.text(radius + 0.02, 1.018, f'{radius:.2f}"', rotation=270, fontsize=7, va="top")
            for level in (0.997, 1.003):
                bottom.axhline(level, color=text, ls=":", lw=0.7, alpha=0.7)
            bottom.set_xlabel("Radius [arcsec]")
        axes[0, 0].set(ylim=(0.601, 1.5), ylabel=r"$F_i / F_{\rm F480M}(<r)$")
        axes[1, 0].set(ylim=(0.975, 1.025), yticks=[0.98, 0.99, 1, 1.01, 1.02], xlim=(0, 1.999),
                       ylabel=r"$F_i / F_{\rm F480M}(<r)$")
        fig.savefig(IMAGES + f"hst-jwst-epsf-growth-curves{'-dark' if dark else ''}.png", dpi=200,
                    bbox_inches="tight", transparent=True)
        plt.close(fig)


if __name__ == "__main__":
    gallery()
    logo()
    if len(sys.argv) > 1:
        for dark in (False, True):
            growth_curves(f"{sys.argv[1]}/psf_growth_curves_all.npz", dark)
            fit_statistics(f"{sys.argv[1]}/output_catalogue/f200w.cat", dark)
