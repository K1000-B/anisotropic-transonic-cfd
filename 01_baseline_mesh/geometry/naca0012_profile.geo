/*
 * Analytical NACA 0012 airfoil.
 * Closed trailing-edge coefficient under development.
 * The existing caps degenerate with this coefficient. Use the reviewed
 * SU2 baseline for simulations until the closed contour is repaired.
 *
 * Required parameters:
 *   Chord
 *   AirfoilX
 *   AirfoilY
 *   GeometrySamples
 */

// ============================================================
// 1. PROFILE COORDINATES
// ============================================================

upper[] = {};
lower[] = {};

For i In {0:GeometrySamples-1}

    // Cosine spacing

    xi = (1-Cos(Pi*i/(GeometrySamples-1)))/2;

    // NACA 0012 thickness distribution

    yt = 0.6*(
          0.2969*Sqrt(xi)
        - 0.1260*xi
        - 0.3516*xi^2
        + 0.2843*xi^3
        - 0.1036*xi^4
    );

    // Upper surface

    p = newp;

    Point(p) = {
        AirfoilX + Chord*xi,
        AirfoilY + Chord*yt,
        0
    };

    upper[] += {p};

    // Lower surface

    If(i == 0)

        lower[] += {p};

    Else

        p = newp;

        Point(p) = {
            AirfoilX + Chord*xi,
            AirfoilY - Chord*yt,
            0
        };

        lower[] += {p};

    EndIf

EndFor

// ============================================================
// 2. REFERENCE POINTS
// ============================================================

nose = upper[0];

teU = upper[GeometrySamples-1];
teL = lower[GeometrySamples-1];

te = newp;

Point(te) = {
    AirfoilX + Chord,
    AirfoilY,
    0
};

// ============================================================
// 3. AIRFOIL CURVES
// ============================================================

u = newl;
Spline(u) = {upper[]};

l = newl;
Spline(l) = {lower[]};

// Existing finite-thickness caps, pending closed-contour revision

capU = newl;
Line(capU) = {teU, te};

capL = newl;
Line(capL) = {te, teL};
