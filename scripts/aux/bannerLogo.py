#!/usr/bin/env python3
"""Generate the start-up banner image stored in source/display/banner.F90.

Renders the Galacticus logo as a small, shaded image with a star field and the
name "Galacticus", reduces it to a short palette, and writes the palette and the
image (one character per pixel) between the "BANNER IMAGE" markers of
source/display/banner.F90.

Usage: bannerLogo.py [--preview preview.png]

Requires numpy and Pillow. Run from the root of a Galacticus checkout.
"""
# Andrew Benson (17-December-2026)
# Contributions to this file made by: Andrew Benson, Claude.
import argparse
import re

import numpy as np
from PIL import Image, ImageFilter

LOGO   = 'docs/New_Logo_Galaxy_192_Transparent.png'
SOURCE = 'source/display/banner.F90'

# Size of the image in pixels. Each character cell of the terminal shows two pixels, one above the other.
WIDTH, HEIGHT = 80, 58
# Height of the galaxy, and the row at which the name begins.
HEIGHT_GALAXY = 50
ROW_NAME      = HEIGHT-6

# The characters used to represent palette entries. Quotes, "!", and "&" are avoided as they are special in Fortran, and ":" as the
# build system can not parse declarations in which a string contains "::".
GLYPHS = '.0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz+-*/=_,;?@'

FONT = {
    'G': ['01110', '10000', '10011', '10001', '01110'],
    'A': ['01110', '10001', '11111', '10001', '10001'],
    'L': ['10000', '10000', '10000', '10000', '11111'],
    'C': ['01111', '10000', '10000', '10000', '01111'],
    'T': ['11111', '00100', '00100', '00100', '00100'],
    'I': ['1'    , '1'    , '1'    , '1'    , '1'    ],
    'U': ['10001', '10001', '10001', '10001', '01110'],
    'S': ['01111', '10000', '01110', '00001', '11110'],
}


def per_channel(function, image):
    """Apply a function to each color channel of an image."""
    return np.stack([function(image[..., k]) for k in range(image.shape[2])], -1)


def blur(image, radius):
    """Return a Gaussian-blurred copy of an image."""
    return per_channel(lambda c: np.asarray(Image.fromarray((c*255).clip(0, 255).astype('u1')).filter(ImageFilter.GaussianBlur(radius)))/255.0, image)


def render():
    """Render the banner, returning an array of RGB colors in the range 0 to 1."""
    logo  = Image.open(LOGO).convert('RGBA')
    logo  = logo.crop(logo.getchannel('A').point(lambda v: 255*(v > 40)).getbbox())
    data  = np.asarray(logo)/255.0
    color = data[..., :3]
    alpha = data[..., 3:]
    height, width = alpha.shape[:2]
    # Separate the yellow (stars) and gray (gas) parts of the logo.
    stellar = np.clip((color[..., :1]-color[..., 2:])/0.35, 0, 1)
    # Shade the stars by distance from the center of the bulge, and increase the contrast of the gas.
    y, x    = np.mgrid[0:height, 0:width]
    radius  = np.hypot(x-0.43*width, y-0.56*height)/width
    radii   = [0.00, 0.12, 0.30, 0.60]
    shades  = np.array([[1.00, 1.00, 0.80], [1.00, 0.97, 0.50], [1.00, 0.86, 0.28], [1.00, 0.80, 0.30]])
    stars   = np.stack([np.interp(radius, radii, shades[:, k]) for k in range(3)], -1)
    silver  = np.array([0.80, 0.82, 0.90])
    gas     = np.clip(color.mean(-1, keepdims=True)*1.15-0.28, 0, 1)*silver
    galaxy  = (stars*stellar+gas*(1-stellar))*alpha
    # Reduce to the final size, and place on a black background.
    size    = (round(HEIGHT_GALAXY*width/height), HEIGHT_GALAXY)
    galaxy  = per_channel(lambda c: np.asarray(Image.fromarray(c.astype('f4')).resize(size, Image.BOX)), galaxy)
    image   = np.zeros((HEIGHT, WIDTH, 3))
    left    = (WIDTH-size[0])//2
    image[1:1+HEIGHT_GALAXY, left:left+size[0]] = galaxy
    sky     = image.max(-1) <= 0.06
    # Add a glow.
    image   = 1-(1-image)*(1-0.35*blur(image, 2))*(1-0.40*blur(image, 6))
    # Add background stars.
    rng     = np.random.default_rng(11)
    tints   = np.array([[1.00, 0.85, 0.70], [0.75, 0.85, 1.00], [1.00, 1.00, 1.00]])
    for _ in range(75):
        i, j = rng.integers(HEIGHT-9), rng.integers(WIDTH)
        if sky[i, j]:
            image[i, j] = np.maximum(image[i, j], (0.15+0.75*rng.random()**2.5)*tints[rng.integers(3)])
    # Add the name.
    name    = np.array([[int(c) for c in '00'.join(FONT[letter][k] for letter in 'GALACTICUS')] for k in range(5)])
    left    = (WIDTH-name.shape[1])//2
    image[ROW_NAME-1:] *= 0.25
    for i, j in zip(*np.nonzero(name)):
        fraction = j/name.shape[1]
        image[ROW_NAME+i, left+j] = (1-fraction)*np.array([1.00, 0.88, 0.35])+fraction*silver
    return image.clip(0, 1)


def quantize(image):
    """Reduce an image to a palette by k-means clustering, returning the palette and the index of each pixel."""
    pixels  = image.reshape(-1, 3)
    # Begin from well-separated colors (repeatedly choosing that furthest from all colors already chosen).
    centers = [np.zeros(3)]
    for _ in range(len(GLYPHS)-1):
        distance = np.min([((pixels-c)**2).sum(-1) for c in centers], 0)
        centers.append(pixels[distance.argmax()])
    centers = np.array(centers)
    for _ in range(50):
        index = ((pixels[:, None]-centers[None])**2).sum(-1).argmin(-1)
        for k in range(1, len(centers)):
            if (index == k).any():
                centers[k] = pixels[index == k].mean(0)
    palette = (centers*255).round().astype(int)
    # Order from dark to light.
    order   = palette.sum(-1).argsort(kind='stable')
    rank    = np.empty_like(order)
    rank[order] = np.arange(len(order))
    return palette[order], rank[index].reshape(image.shape[:2])


def fortran(palette, index):
    """Return Fortran declarations of the palette and image."""
    def rows(strings):
        return ', &\n'.join(f"       &  '{string}'" for string in strings)
    colors = [f'{r:02x}{g:02x}{b:02x}' for r, g, b in palette]
    colors = [', '.join(f"'{c}'" for c in colors[i:i+12]) for i in range(0, len(colors), 12)]
    return '\n'.join([
        f"  integer          , parameter                         :: imageWidth   ={WIDTH}, imageHeight={HEIGHT}, paletteSize={len(palette)}",
        f"  character(len={len(palette)}), parameter                         :: paletteGlyphs='{GLYPHS}'",
        "  character(len=6 ), parameter, dimension(paletteSize) :: palette      =["+' '*57+"&",
        ', &\n'.join(f'       &  {c}' for c in colors)+' &',
        "       & ]",
        "  character(len=imageWidth), parameter, dimension(imageHeight) :: image=[ &",
        rows(''.join(GLYPHS[k] for k in row) for row in index)+' &',
        "       & ]",
    ])


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--preview', help='also write a PNG preview of the banner to this file')
    options = parser.parse_args()
    palette, index = quantize(render())
    with open(SOURCE) as f:
        source = f.read()
    source, count = re.subn(r'(  ! BEGIN BANNER IMAGE[^\n]*\n).*?(\n  ! END BANNER IMAGE)',
                            lambda m: m.group(1)+fortran(palette, index)+m.group(2), source, flags=re.S)
    if count != 1:
        raise SystemExit(f'could not find the banner image markers in {SOURCE}')
    with open(SOURCE, 'w') as f:
        f.write(source)
    if options.preview:
        Image.fromarray(palette[index].astype('u1')).resize((WIDTH*10, HEIGHT*10), 0).save(options.preview)


if __name__ == '__main__':
    main()
