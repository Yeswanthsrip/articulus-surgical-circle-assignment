from dataclasses import dataclass
import math


class Config:
    GRID_SIZE: int = 20
    CANVAS_SIZE_PX: int = 640
    MARGIN_PX: int = 50
    POINT_RADIUS_PX: int = 4
    CLICK_TOLERANCE_GRID: float = 0.40

    THICK_WIDTH_PX: float = 2.6
    THIN_WIDTH_PX: float = 1.2

    COLOR_BG: str = "#FFFFFF"
    COLOR_INACTIVE: str = "#B4B4B4"
    COLOR_ACTIVE: str = "#0046DC"
    COLOR_BOUND: str = "#DC1E1E"
    COLOR_ELLIPSE: str = "#009646"


@dataclass(frozen=True)
class Point2D:
    x: float
    y: float

    def distance_to(self, other: "Point2D") -> float:
        return math.hypot(self.x - other.x, self.y - other.y)


@dataclass(frozen=True)
class Circle:
    center: Point2D
    radius: float


@dataclass(frozen=True)
class Ellipse:
    center: Point2D
    semi_major: float
    semi_minor: float
    angle_rad: float


class CoordinateMapper:
    """Translates between logical [0, GRID_SIZE - 1] grid coordinates and canvas pixels."""

    def __init__(self, canvas_size_px: int, margin_px: int, grid_size: int) -> None:
        self._origin_px = float(margin_px)
        self._spacing_px = float(canvas_size_px - 2 * margin_px) / float(grid_size - 1)

    def screen_to_grid(self, pixel_x: float, pixel_y: float) -> Point2D:
        gx = (pixel_x - self._origin_px) / self._spacing_px
        gy = (pixel_y - self._origin_px) / self._spacing_px
        return Point2D(gx, gy)

    def grid_to_screen(self, gx: float, gy: float) -> tuple[float, float]:
        sx = self._origin_px + gx * self._spacing_px
        sy = self._origin_px + gy * self._spacing_px
        return sx, sy

    def grid_length_to_screen(self, length: float) -> float:
        return length * self._spacing_px