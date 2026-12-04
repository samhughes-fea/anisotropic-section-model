# anisotropic_section_model/closed_form.py
"""Closed-form section properties: rectangle, I-section, channel (A, I_y, I_z, J_t, kappa, y_sc, z_sc).

These are 1d-fem's classical section inputs, so they are in the engine frame (``axes``):
beam axis x, section axes (y, z). In the public frame B (``axes``) the engine's y and z
are Y and X, so ``I_y`` (= int z^2) is B's ``I_YY`` (= int X^2) and ``I_z`` (= int y^2)
B's ``I_XX`` (= int Y^2).

Every function returns, about the centroid and in m^2, m^4:

- ``A``, ``I_y = int z^2 dA``, ``I_z = int y^2 dA``;
- ``J_t``, the Saint-Venant torsion constant: torsional stiffness ``G J_t`` only;
- ``I_p = int (y^2 + z^2) dA = I_y + I_z``, the polar second moment: rotary inertia
  ``rho I_p`` and the Wagner term only. ``J_t < I_p`` for every section here;
- ``I_x``, the same number as ``I_p`` under ``section.txt``'s column name;
- ``kappa`` and the shear-centre offset ``(y_sc, z_sc)`` from the centroid.

``SectionAnalysis.from_isotropic`` takes ``I_p=`` and ``J_t=`` as they are; in frame B
``I_y`` is its ``I_YY``, ``I_z`` its ``I_XX`` and ``(y_sc, z_sc)`` its ``(Y_sc, X_sc)``.
"""

from typing import Dict


def rectangle_properties(
    width: float,
    height: float,
) -> Dict[str, float]:
    """
    Section properties for a rectangle (centroid at origin, width along y, height along z).

    Parameters
    ----------
    width : float
        Width (y-direction) [m].
    height : float
        Height (z-direction) [m].

    Returns
    -------
    dict
        A, I_p, I_x, I_y, I_z, J_t, kappa, y_sc, z_sc (see the module notes); y_sc = z_sc = 0.

    Examples
    --------
    A 0.1 m by 0.2 m rectangle: ``I_y = w h^3 / 12`` and ``I_z = h w^3 / 12``.

    >>> from anisotropic_section_model import rectangle_properties
    >>> p = rectangle_properties(width=0.1, height=0.2)
    >>> round(p["A"], 6), round(p["I_y"] * 1e5, 4), round(p["I_z"] * 1e5, 4)
    (0.02, 6.6667, 1.6667)
    """
    if width <= 0 or height <= 0:
        raise ValueError("width and height must be positive")
    b, h = width, height
    A = b * h
    # I_y = second moment about y (z^2 integrated): I_y = b*h^3/12
    I_y = (b * h**3) / 12.0
    # I_z = second moment about z (y^2 integrated): I_z = h*b^3/12
    I_z = (h * b**3) / 12.0
    # Saint-Venant torsion constant (Roark): J_t = (1/3) max(b,h) min(b,h)^3 (1 - 0.63 r (1 - r^4/12)), r = min/max
    small, large = min(b, h), max(b, h)
    ratio = small / large
    J_t = (1.0 / 3.0) * large * small**3 * (1.0 - 0.63 * ratio * (1.0 - ratio**4 / 12.0))
    kappa = 5.0 / 6.0  # rectangular section
    y_sc = 0.0
    z_sc = 0.0
    return {
        "A": A,
        "I_p": I_y + I_z,
        "I_x": I_y + I_z,
        "I_y": I_y,
        "I_z": I_z,
        "J_t": J_t,
        "kappa": kappa,
        "y_sc": y_sc,
        "z_sc": z_sc,
    }


def i_section_properties(
    width_flange: float,
    height_web: float,
    thickness_flange: float,
    thickness_web: float,
) -> Dict[str, float]:
    """
    Section properties for a doubly symmetric I-section (centroid at origin).

    Parameters
    ----------
    width_flange : float
        Total flange width (y-direction) [m].
    height_web : float
        Web height between inner flange faces [m].
    thickness_flange : float
        Flange thickness [m].
    thickness_web : float
        Web thickness [m].

    Returns
    -------
    dict
        A, I_p, I_x, I_y, I_z, J_t, kappa, y_sc, z_sc (see the module notes). Shear centre at
        the centroid (0, 0).
    """
    if any(x <= 0 for x in (width_flange, height_web, thickness_flange, thickness_web)):
        raise ValueError("I-section dimensions must be positive")
    b, h_w, t_f, t_w = width_flange, height_web, thickness_flange, thickness_web
    h_total = h_w + 2 * t_f
    A = 2 * b * t_f + h_w * t_w
    # I_y = int z^2 dA (strong axis: the flanges are at z = +-(h_w + t_f) / 2)
    I_y = (b * h_total**3 - (b - t_w) * h_w**3) / 12.0
    # I_z = int y^2 dA (weak axis: the flanges' own width)
    I_z = (2 * t_f * b**3 + h_w * t_w**3) / 12.0
    # Torsion constant (thin-walled I): J_t ≈ (2*b*t_f^3 + h_w*t_w^3)/3
    J_t = (2 * b * t_f**3 + h_w * t_w**3) / 3.0
    kappa = 5.0 / 6.0  # typical for I
    y_sc = 0.0
    z_sc = 0.0
    return {
        "A": A,
        "I_p": I_y + I_z,
        "I_x": I_y + I_z,
        "I_y": I_y,
        "I_z": I_z,
        "J_t": J_t,
        "kappa": kappa,
        "y_sc": y_sc,
        "z_sc": z_sc,
    }


def channel_properties(
    width_flange: float,
    height_web: float,
    thickness_flange: float,
    thickness_web: float,
) -> Dict[str, float]:
    """
    Section properties for a channel (open thin-walled): U-section with flanges at top and bottom.

    Thin-walled mid-line idealisation: the web's mid-line lies along z at y = 0, length
    ``height_web``; the flanges' mid-lines run from the web to y = ``width_flange`` at
    z = +-height_web / 2. The centroid is at y_c = b_f^2 t_f / A from the web. The shear
    centre lies outside the section, e = 3 b_f^2 t_f / (h_w t_w + 6 b_f t_f) from the web
    on the side away from the flanges, so ``y_sc = -(e + y_c)`` relative to the centroid.

    Parameters
    ----------
    width_flange : float
        Flange width, web mid-line to flange tip (y-direction) [m].
    height_web : float
        Distance between the flange mid-lines (z-direction) [m].
    thickness_flange : float
        Flange thickness [m].
    thickness_web : float
        Web thickness [m].

    Returns
    -------
    dict
        A, I_p, I_x, I_y, I_z, J_t, kappa, y_sc, z_sc (see the module notes). y_sc is the shear
        centre offset from the centroid.

    Examples
    --------
    The shear centre lies on the far side of the web from the flanges:

    >>> from anisotropic_section_model import channel_properties
    >>> p = channel_properties(width_flange=0.05, height_web=0.2,
    ...                        thickness_flange=0.004, thickness_web=0.006)
    >>> round(p["A"], 6), round(p["y_sc"], 5), p["z_sc"]
    (0.0016, -0.01875, 0.0)
    """
    if any(x <= 0 for x in (width_flange, height_web, thickness_flange, thickness_web)):
        raise ValueError("Channel dimensions must be positive")
    b_f, h_w, t_f, t_w = width_flange, height_web, thickness_flange, thickness_web
    # Thin-walled mid-line idealisation: web mid-line at y = 0 from z = -h_w/2 to h_w/2,
    # flange mid-lines at z = +-h_w/2 from y = 0 to b_f.
    A = h_w * t_w + 2 * b_f * t_f
    y_c = (b_f * b_f * t_f) / A  # centroid, from the web
    # I_y = int z^2 dA about the centroid: web plus the flanges at z = +-h_w/2
    I_y = t_w * h_w**3 / 12.0 + 2.0 * (b_f * t_f**3 / 12.0 + b_f * t_f * (h_w / 2.0) ** 2)
    # I_z = int y^2 dA about the centroid: web at y = -y_c, flange centres at b_f/2 - y_c
    d_flange = b_f / 2.0 - y_c
    I_z = h_w * t_w**3 / 12.0 + h_w * t_w * y_c**2 + 2.0 * (t_f * b_f**3 / 12.0 + b_f * t_f * d_flange**2)
    # Torsion constant (thin-walled open): J_t = (1/3) sum(b t^3)
    J_t = (1.0 / 3.0) * (h_w * t_w**3 + 2 * b_f * t_f**3)
    # Shear centre: e = 3 b_f^2 t_f / (h_w t_w + 6 b_f t_f) from the web, on the side away
    # from the flanges; the centroid is y_c on the flange side, so y_sc = -(e + y_c).
    e = (3 * b_f * b_f * t_f) / (h_w * t_w + 6 * b_f * t_f)
    y_sc = -(e + y_c)
    z_sc = 0.0
    kappa = 5.0 / 6.0
    return {
        "A": A,
        "I_p": I_y + I_z,
        "I_x": I_y + I_z,
        "I_y": I_y,
        "I_z": I_z,
        "J_t": J_t,
        "kappa": kappa,
        "y_sc": y_sc,
        "z_sc": z_sc,
    }
