from dataclasses import dataclass
import tkinter as tk
from typing import Optional
from geometry import Circle, Config, CoordinateMapper, Point2D


@dataclass
class RasterResult:
    highlighted: list[list[bool]]
    user_circle: Circle
    inner_circle: Optional[Circle]
    outer_circle: Optional[Circle]


class CircleRasterizerApp:
    """
    Problem 1: Rasterizes an unsnapped user-dragged circle onto a 20x20 grid,
    highlights nearest-neighbor grid vertices in blue, and renders the user circle
    (thick blue) plus inner and outer bounding circles (thin red).
    """

    def __init__(self, root: tk.Tk) -> None:
        self._root = root
        self._root.title("Problem 1 - Circle Rasterization")

        size = Config.CANVAS_SIZE_PX
        self._mapper = CoordinateMapper(size, Config.MARGIN_PX, Config.GRID_SIZE)
        self._canvas = tk.Canvas(
            root, width=size, height=size, bg=Config.COLOR_BG, highlightthickness=0
        )
        self._canvas.pack()

        self._drag_center: Optional[Point2D] = None
        self._current_radius: float = 0.0
        self._is_dragging: bool = False
        self._result: Optional[RasterResult] = None

        self._canvas.bind("<ButtonPress-1>", self._on_mouse_down)
        self._canvas.bind("<B1-Motion>", self._on_mouse_drag)
        self._canvas.bind("<ButtonRelease-1>", self._on_mouse_up)

        self._render()

    @staticmethod
    def rasterize_circle(circle: Circle) -> RasterResult:
        """
        Selects grid vertices within half a grid unit (|d - R| <= 0.5) of the continuous
        circle boundary and computes concentric inner and outer bounding radii.
        """
        n = Config.GRID_SIZE
        active = [[False] * n for _ in range(n)]
        min_dist = float("inf")
        max_dist = float("-inf")
        any_selected = False

        for row in range(n):
            for col in range(n):
                dist = circle.center.distance_to(Point2D(float(col), float(row)))
                if abs(dist - circle.radius) <= 0.5:
                    active[row][col] = True
                    any_selected = True
                    min_dist = min(min_dist, dist)
                    max_dist = max(max_dist, dist)

        inner = Circle(circle.center, min_dist) if any_selected else None
        outer = Circle(circle.center, max_dist) if any_selected else None
        return RasterResult(active, circle, inner, outer)

    def _on_mouse_down(self, event: tk.Event) -> None:
        self._result = None
        self._drag_center = self._mapper.screen_to_grid(event.x, event.y)
        self._current_radius = 0.0
        self._is_dragging = True
        self._render()

    def _on_mouse_drag(self, event: tk.Event) -> None:
        if self._is_dragging and self._drag_center is not None:
            current_pt = self._mapper.screen_to_grid(event.x, event.y)
            self._current_radius = self._drag_center.distance_to(current_pt)
            self._render()

    def _on_mouse_up(self, event: tk.Event) -> None:
        if self._is_dragging and self._drag_center is not None:
            release_pt = self._mapper.screen_to_grid(event.x, event.y)
            self._current_radius = self._drag_center.distance_to(release_pt)
            self._is_dragging = False
            self._result = self.rasterize_circle(
                Circle(self._drag_center, self._current_radius)
            )
            self._render()

    def _draw_circle(self, circle: Circle, color: str, width: float) -> None:
        cx, cy = self._mapper.grid_to_screen(circle.center.x, circle.center.y)
        r_px = self._mapper.grid_length_to_screen(circle.radius)
        self._canvas.create_oval(
            cx - r_px, cy - r_px, cx + r_px, cy + r_px, outline=color, width=width
        )

    def _render(self) -> None:
        self._canvas.delete("all")
        n = Config.GRID_SIZE
        r = Config.POINT_RADIUS_PX

        for row in range(n):
            for col in range(n):
                is_blue = self._result is not None and self._result.highlighted[row][col]
                color = Config.COLOR_ACTIVE if is_blue else Config.COLOR_INACTIVE
                sx, sy = self._mapper.grid_to_screen(float(col), float(row))
                self._canvas.create_oval(
                    sx - r, sy - r, sx + r, sy + r, fill=color, outline=""
                )

        if self._is_dragging and self._drag_center is not None and self._current_radius > 0:
            self._draw_circle(
                Circle(self._drag_center, self._current_radius),
                Config.COLOR_ACTIVE,
                Config.THICK_WIDTH_PX,
            )
        elif self._result is not None:
            self._draw_circle(
                self._result.user_circle, Config.COLOR_ACTIVE, Config.THICK_WIDTH_PX
            )
            if self._result.inner_circle is not None:
                self._draw_circle(
                    self._result.inner_circle, Config.COLOR_BOUND, Config.THIN_WIDTH_PX
                )
            if self._result.outer_circle is not None:
                self._draw_circle(
                    self._result.outer_circle, Config.COLOR_BOUND, Config.THIN_WIDTH_PX
                )


def main() -> None:
    root = tk.Tk()
    CircleRasterizerApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()