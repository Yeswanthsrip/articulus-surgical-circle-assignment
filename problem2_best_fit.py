import math
import tkinter as tk
from typing import Optional
from geometry import Circle, Config, CoordinateMapper, Ellipse, Point2D


class ConicFitter:
    """Pure-Python analytical least-squares solvers for circles and ellipses."""

    @staticmethod
    def fit_circle(points: list[Point2D]) -> Optional[Circle]:
        """
        Centroid-shifted Kasa algebraic least-squares circle fit.
        Solves 2*u_i*u_c + 2*v_i*v_c + K = u_i^2 + v_i^2 in O(N) time.
        """
        m = len(points)
        if m < 3:
            return None

        mean_x = sum(p.x for p in points) / m
        mean_y = sum(p.y for p in points) / m

        suu = suv = svv = 0.0
        suuu = suvv = svvv = svuu = 0.0

        for p in points:
            u = p.x - mean_x
            v = p.y - mean_y
            uu = u * u
            vv = v * v
            suu += uu
            svv += vv
            suv += u * v
            suuu += uu * u
            svvv += vv * v
            suvv += u * vv
            svuu += v * uu

        det = suu * svv - suv * suv
        if abs(det) < 1e-10:
            return None

        rhs1 = 0.5 * (suuu + suvv)
        rhs2 = 0.5 * (svvv + svuu)

        uc = (rhs1 * svv - rhs2 * suv) / det
        vc = (suu * rhs2 - suv * rhs1) / det

        cx = mean_x + uc
        cy = mean_y + vc
        radius = math.sqrt(uc * uc + vc * vc + (suu + svv) / m)
        return Circle(Point2D(cx, cy), radius)

    @staticmethod
    def fit_ellipse(points: list[Point2D]) -> Optional[Ellipse]:
        """
        Extra Credit: Fitzgibbon's Direct Least-Squares Ellipse Fit.
        Fits Ax^2 + Bxy + Cy^2 + Dx + Ey + F = 0 subject to 4AC - B^2 > 0
        using Schur complement reduction to a 3x3 eigenproblem.
        """
        n = len(points)
        if n < 5:
            return None

        mx = sum(p.x for p in points) / n
        my = sum(p.y for p in points) / n

        s11 = [[0.0] * 3 for _ in range(3)]
        s12 = [[0.0] * 3 for _ in range(3)]
        s22 = [[0.0] * 3 for _ in range(3)]

        for p in points:
            x = p.x - mx
            y = p.y - my
            d1 = (x * x, x * y, y * y)
            d2 = (x, y, 1.0)
            for r in range(3):
                for c in range(3):
                    s11[r][c] += d1[r] * d1[c]
                    s12[r][c] += d1[r] * d2[c]
                    s22[r][c] += d2[r] * d2[c]

        s22_inv = ConicFitter._invert_3x3(s22)
        if s22_inv is None:
            return None

        # T = -S22^-1 * S12^T
        t_mat = [[0.0] * 3 for _ in range(3)]
        for r in range(3):
            for c in range(3):
                t_mat[r][c] = -sum(s22_inv[r][k] * s12[c][k] for k in range(3))

        # M_red = S11 + S12 * T
        m_red = [[0.0] * 3 for _ in range(3)]
        for r in range(3):
            for c in range(3):
                m_red[r][c] = s11[r][c] + sum(s12[r][k] * t_mat[k][c] for k in range(3))

        # M = C1^-1 * M_red where C1^-1 = [[0, 0, 0.5], [0, -1, 0], [0.5, 0, 0]]
        m_mat = [
            [0.5 * m_red[2][c] for c in range(3)],
            [-m_red[1][c] for c in range(3)],
            [0.5 * m_red[0][c] for c in range(3)],
        ]

        a1 = ConicFitter._find_ellipse_eigenvector(m_mat)
        if a1 is None:
            return None

        a, b, c = a1
        d = t_mat[0][0] * a + t_mat[0][1] * b + t_mat[0][2] * c
        e = t_mat[1][0] * a + t_mat[1][1] * b + t_mat[1][2] * c
        f = t_mat[2][0] * a + t_mat[2][1] * b + t_mat[2][2] * c

        disc = b * b - 4.0 * a * c
        if disc >= 0.0:
            return None

        xc = (2.0 * c * d - b * e) / disc
        yc = (2.0 * a * e - b * d) / disc

        num = 2.0 * (a * e * e + c * d * d - b * d * e + disc * f)
        root = math.hypot(a - c, b)
        den1 = disc * (root - (a + c))
        den2 = disc * (-root - (a + c))
        if den1 <= 0.0 or den2 <= 0.0:
            return None

        semi_major = math.sqrt(num / den1)
        semi_minor = math.sqrt(num / den2)
        theta = 0.5 * math.atan2(b, a - c)
        return Ellipse(Point2D(mx + xc, my + yc), semi_major, semi_minor, theta)

    @staticmethod
    def _find_ellipse_eigenvector(m: list[list[float]]) -> Optional[tuple[float, float, float]]:
        best_vec: Optional[tuple[float, float, float]] = None
        best_res = float("inf")

        for step in range(-1, 200):
            shift = step * 0.05
            shifted = [
                [m[r][c] - (shift if r == c else 0.0) for c in range(3)]
                for r in range(3)
            ]
            inv = ConicFitter._invert_3x3(shifted)
            if inv is None:
                continue

            v0, v1, v2 = 0.5, 0.0, 0.5
            for _ in range(15):
                n0 = inv[0][0] * v0 + inv[0][1] * v1 + inv[0][2] * v2
                n1 = inv[1][0] * v0 + inv[1][1] * v1 + inv[1][2] * v2
                n2 = inv[2][0] * v0 + inv[2][1] * v1 + inv[2][2] * v2
                norm = math.sqrt(n0 * n0 + n1 * n1 + n2 * n2)
                if norm < 1e-12:
                    break
                v0, v1, v2 = n0 / norm, n1 / norm, n2 / norm

            if 4.0 * v0 * v2 - v1 * v1 > 1e-8:
                mv0 = m[0][0] * v0 + m[0][1] * v1 + m[0][2] * v2
                mv1 = m[1][0] * v0 + m[1][1] * v1 + m[1][2] * v2
                mv2 = m[2][0] * v0 + m[2][1] * v1 + m[2][2] * v2
                lam = v0 * mv0 + v1 * mv1 + v2 * mv2
                res = math.sqrt(
                    (mv0 - lam * v0) ** 2 + (mv1 - lam * v1) ** 2 + (mv2 - lam * v2) ** 2
                )
                if res < best_res:
                    best_res = res
                    best_vec = (v0, v1, v2)

        return best_vec

    @staticmethod
    def _invert_3x3(a: list[list[float]]) -> Optional[list[list[float]]]:
        c00 = a[1][1] * a[2][2] - a[1][2] * a[2][1]
        c01 = -(a[1][0] * a[2][2] - a[1][2] * a[2][0])
        c02 = a[1][0] * a[2][1] - a[1][1] * a[2][0]

        det = a[0][0] * c00 + a[0][1] * c01 + a[0][2] * c02
        if abs(det) < 1e-12:
            return None

        inv_det = 1.0 / det
        return [
            [
                c00 * inv_det,
                -(a[0][1] * a[2][2] - a[0][2] * a[2][1]) * inv_det,
                (a[0][1] * a[1][2] - a[0][2] * a[1][1]) * inv_det,
            ],
            [
                c01 * inv_det,
                (a[0][0] * a[2][2] - a[0][2] * a[2][0]) * inv_det,
                -(a[0][0] * a[1][2] - a[0][2] * a[1][0]) * inv_det,
            ],
            [
                c02 * inv_det,
                -(a[0][0] * a[2][1] - a[0][1] * a[2][0]) * inv_det,
                (a[0][0] * a[1][1] - a[0][1] * a[1][0]) * inv_det,
            ],
        ]


class BestFitApp:
    """
    Problem 2 + Extra Credit: Allows clicking grid vertices to toggle blue/gray,
    press 'G' to generate best-fit circle, 'E' for best-fit ellipse, 'C' to clear.
    """

    def __init__(self, root: tk.Tk) -> None:
        self._root = root
        self._root.title("Problem 2 - Best-Fit Circle & Ellipse")

        n = Config.GRID_SIZE
        size = Config.CANVAS_SIZE_PX
        self._selected = [[False] * n for _ in range(n)]
        self._mapper = CoordinateMapper(size, Config.MARGIN_PX, n)
        self._fitted_circle: Optional[Circle] = None
        self._fitted_ellipse: Optional[Ellipse] = None

        self._canvas = tk.Canvas(
            root, width=size, height=size, bg=Config.COLOR_BG, highlightthickness=0
        )
        self._canvas.pack()

        self._canvas.bind("<ButtonPress-1>", self._on_click)
        self._root.bind("<KeyPress>", self._on_key)

        self._render()

    def _on_click(self, event: tk.Event) -> None:
        g_pt = self._mapper.screen_to_grid(event.x, event.y)
        col = round(g_pt.x)
        row = round(g_pt.y)
        n = Config.GRID_SIZE

        if 0 <= col < n and 0 <= row < n:
            if g_pt.distance_to(Point2D(float(col), float(row))) <= Config.CLICK_TOLERANCE_GRID:
                self._selected[row][col] = not self._selected[row][col]
                self._fitted_circle = None
                self._fitted_ellipse = None
                self._render()

    def _on_key(self, event: tk.Event) -> None:
        key = event.char.upper()
        if key == "G":
            pts = self._get_selected_points()
            self._fitted_circle = ConicFitter.fit_circle(pts)
            self._render()
        elif key == "E":
            pts = self._get_selected_points()
            self._fitted_ellipse = ConicFitter.fit_ellipse(pts)
            self._render()
        elif key == "C":
            self._clear()

    def _clear(self) -> None:
        n = Config.GRID_SIZE
        self._selected = [[False] * n for _ in range(n)]
        self._fitted_circle = None
        self._fitted_ellipse = None
        self._render()

    def _get_selected_points(self) -> list[Point2D]:
        pts: list[Point2D] = []
        n = Config.GRID_SIZE
        for r in range(n):
            for c in range(n):
                if self._selected[r][c]:
                    pts.append(Point2D(float(c), float(r)))
        return pts

    def _draw_rotated_ellipse(self, ellipse: Ellipse) -> None:
        """Samples parametric rotated ellipse into a smooth screen-space polygon."""
        steps = 120
        cos_t = math.cos(ellipse.angle_rad)
        sin_t = math.sin(ellipse.angle_rad)
        coords: list[float] = []

        for i in range(steps):
            phi = (2.0 * math.pi * i) / steps
            lx = ellipse.semi_major * math.cos(phi)
            ly = ellipse.semi_minor * math.sin(phi)
            gx = ellipse.center.x + lx * cos_t - ly * sin_t
            gy = ellipse.center.y + lx * sin_t + ly * cos_t
            sx, sy = self._mapper.grid_to_screen(gx, gy)
            coords.extend((sx, sy))

        self._canvas.create_polygon(
            *coords, fill="", outline=Config.COLOR_ELLIPSE, width=Config.THICK_WIDTH_PX, smooth=True
        )

    def _render(self) -> None:
        self._canvas.delete("all")
        n = Config.GRID_SIZE
        r = Config.POINT_RADIUS_PX

        for row in range(n):
            for col in range(n):
                color = Config.COLOR_ACTIVE if self._selected[row][col] else Config.COLOR_INACTIVE
                sx, sy = self._mapper.grid_to_screen(float(col), float(row))
                self._canvas.create_oval(
                    sx - r, sy - r, sx + r, sy + r, fill=color, outline=""
                )

        if self._fitted_circle is not None:
            cx, cy = self._mapper.grid_to_screen(
                self._fitted_circle.center.x, self._fitted_circle.center.y
            )
            r_px = self._mapper.grid_length_to_screen(self._fitted_circle.radius)
            self._canvas.create_oval(
                cx - r_px,
                cy - r_px,
                cx + r_px,
                cy + r_px,
                outline=Config.COLOR_ACTIVE,
                width=Config.THICK_WIDTH_PX,
            )

        if self._fitted_ellipse is not None:
            self._draw_rotated_ellipse(self._fitted_ellipse)

        self._canvas.create_text(
            Config.CANVAS_SIZE_PX // 2,
            20,
            text="Click points to toggle | [G] Best-Fit Circle | [E] Best-Fit Ellipse | [C] Clear",
            fill="#333333",
        )


def main() -> None:
    root = tk.Tk()
    BestFitApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()