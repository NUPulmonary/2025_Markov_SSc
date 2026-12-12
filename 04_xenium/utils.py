"""Helper functions for the Xenium figure notebooks (steps 09-11).

Author: Nikolay Markov.
Functions used in 09_figure_plots, 10_im_figure_plots and 11_regions_plots.
"""
import io
import pathlib
import functools
from typing import List, Optional

import pandas as pd
import matplotlib as mpl
import seaborn as sns


# Alveoli outlines exported from Xenium Explorer, one folder per slide
BASE = pathlib.Path('alveoli/')


@functools.lru_cache()
def get_sample_meta():
    # Xenium output folder -> Xenium sample ID -> tissue block ID
    folder_to_sample = """output-XETG00190__0043023__Misharin_hLung_1__20240711__183458	Human	Lung	XEN0182	LT0320
    output-XETG00190__0043023__Misharin_hLung_2__20240711__183459	Human	Lung	XEN0183	LT0323
    output-XETG00190__0043023__Misharin_hLung_3__20240711__183459	Human	Lung	XEN0184	LTR722
    output-XETG00190__0043023__Misharin_hLung_4__20240711__183459	Human	Lung	XEN0185	LTR571
    output-XETG00190__0043023__Misharin_hLung_5__20240711__183459	Human	Lung	XEN0186	LT0314
    output-XETG00190__0043030__Misharin_hLung_1__20240711__183459	Human	Lung	XEN0187	LT0151
    output-XETG00190__0043030__Misharin_hLung_2__20240711__183459	Human	Lung	XEN0188	LTR572
    output-XETG00190__0043030__Misharin_hLung_3__20240711__183459	Human	Lung	XEN0189	LTR580
    output-XETG00190__0043030__Misharin_hLung_4__20240711__183459	Human	Lung	XEN0190	LTR579
    output-XETG00190__0043030__Misharin_hLung_5__20240711__183459	Human	Lung	XEN0191	LT0143
    output-XETG00190__0043030__Misharin_hLung_6__20240711__183459	Human	Lung	XEN0192	LT0145"""
    folder_to_sample = pd.read_table(
        io.StringIO(folder_to_sample),
        header=None,
        names=['folder', '_', '__', 'block_id', 'sample_id']
    )
    folder_to_sample.folder = folder_to_sample.folder.str.strip()
    return folder_to_sample


def load_data():
    """Load alveoli outlines: {sample_id: DataFrame of polygon vertices X, Y, region, alveoli}."""
    data = {}
    for p in BASE.iterdir():
        if not p.is_dir():
            continue
        current_block = None
        for _, r in get_sample_meta().iterrows():
            if r.folder in p.name:
                current_block = r.block_id
                break
        if current_block is None:
            raise ValueError(f'Block for {p.name} not found')
        # cells, coords
        data_slice = []
        all_alveoli = []
        for f in p.glob('**/*.csv'):
            if f.name.startswith('.'):
                continue
            info = f.stem.split('_')
            d = pd.read_csv(f, skiprows=2)
            region_num = int(info[1][1:])
            alveoli_num = int(info[2][1:])
            d['region'] = region_num
            d['alveoli'] = f'{region_num}_{alveoli_num}'
            if info[-1] == 'cells':
                continue
            else:
                all_alveoli.append((region_num, alveoli_num, f'{region_num}_{alveoli_num}'))
                data_slice.append(d)
        data_slice = pd.concat(data_slice, ignore_index=True)
        data[current_block] = data_slice
    return data


def get_color_annotations(df, mapping):
    result = []
    for column, palette in mapping.items():
        values = df[column].unique()
        if pd.api.types.is_categorical_dtype(df[column]):
            values = df[column].cat.categories
        if pd.api.types.is_numeric_dtype(df[column]):
            values = (df[column] - df[column].min()) / (df[column].max() - df[column].min())
            if not isinstance(palette, mpl.colors.Colormap):
                palette = sns.color_palette(palette, as_cmap=True)
            colors = palette(values)
            colors = [mpl.colors.to_hex(color) for color in colors]
            colors = pd.Series(colors, index=values.index, name=column)
        else:
            lut = dict(zip(values, sns.color_palette(palette, n_colors=values.size).as_hex()))
            colors = df[column].map(lut)
        result.append(colors)
    return pd.concat(result, axis=1)


def create_alveolus_patch(coords, **kwargs):
    alveolus = mpl.path.Path(
        vertices=[
            (r.X, r.Y)
            for _, r
            in coords.iterrows()
        ],
        codes=(
            [mpl.path.Path.MOVETO]
            + [mpl.path.Path.LINETO] * (coords.shape[0] - 2)
            + [mpl.path.Path.CLOSEPOLY]
        )
    )
    if 'facecolor' not in kwargs:
        kwargs['facecolor'] = '#00000022'
    return mpl.patches.PathPatch(alveolus, **kwargs)


def select_cells(adata, sample, coords):
    x0, x1 = coords.X.min(), coords.X.max()
    y0, y1 = coords.Y.min(), coords.Y.max()
    return adata.obs[
        adata.obs.x_centroid.ge(x0)
        & adata.obs.x_centroid.le(x1)
        & adata.obs.y_centroid.ge(y0)
        & adata.obs.y_centroid.le(y1)
        & adata.obs['sample'].eq(sample)
    ]


def get_alveoli_cells(adata, data, sample, region):
    data_slice = data[sample].loc[data[sample].region.eq(region)]
    cells = select_cells(adata, sample, data_slice)
    result = pd.DataFrame(index=cells.index)
    for alveolus in data_slice.alveoli.unique():
        alveolus_slice = data_slice.loc[data_slice.alveoli.eq(alveolus)]
        patch = create_alveolus_patch(alveolus_slice)
        path = patch.get_path()
        result[alveolus] = path.contains_points(cells[['x_centroid', 'y_centroid']].to_numpy())
    return result


def count_region_cells(
        adata,
        data,
        sample,
        region,
        cell_type_field,
        assign_nearby: Optional[List[str]] = None,
        assign_nearby_distance: Optional[float] = 10
):
    """Assign cells to the alveoli of one region.

    Cells inside an alveolus polygon are assigned to it. Cells of the types listed in
    ``assign_nearby`` that are outside all polygons are assigned to the nearest alveolus
    if they are within ``assign_nearby_distance`` (µm) of its outline.
    Returns a long table with columns alveolus, cell_type, cell_id.
    """
    if assign_nearby is not None:
        if assign_nearby_distance is None:
            raise ValueError('assign_nearby_distance must be set if assign_nearby is set')
    else:
        assign_nearby = []

    r1_cells = get_alveoli_cells(adata, data, sample, region)
    r1_cells = r1_cells.join(adata.obs[
        [cell_type_field, 'x_centroid', 'y_centroid']
    ])

    # assign nearby cells
    cells_to_check = r1_cells.loc[
        r1_cells[cell_type_field].isin(assign_nearby)
        & r1_cells.loc[:, r1_cells.columns[:-3]].sum(axis=1).eq(0)
    ].copy()

    # build polygons for the region's alveoli
    polygons = []
    data_slice = data[sample].loc[data[sample].region.eq(region)]
    for alveolus in data_slice.alveoli.unique():
        alveolus_slice = data_slice.loc[data_slice.alveoli.eq(alveolus)]
        polygon = Polygon([
            Point(xy)
            for xy
            in zip(alveolus_slice.X, alveolus_slice.Y)
        ])
        polygon.name = alveolus
        polygons.append(polygon)

    # compute the distance to the nearest alveolus
    result = []
    for _, cell in cells_to_check.iterrows():
        mac_point = Point(cell.x_centroid, cell.y_centroid)
        min_distance = _inf
        nearest_polygon = None
        nearest_point = None
        for polygon in polygons:
            nearest, nearestNormsqr = polygon.perimeter_nearest_to(mac_point)
            if nearestNormsqr < min_distance:
                min_distance = nearestNormsqr
                nearest_polygon = polygon
                nearest_point = nearest
        result.append((nearest_point, min_distance, nearest_polygon.name))
    result = pd.DataFrame(result, columns=['nearest_point', 'distance_sq', 'alveolus'])
    cells_to_check = pd.concat([cells_to_check.reset_index(names='index'), result], axis=1)
    cells_to_check = cells_to_check.set_index('index')

    # assign the cell to the nearest alveolus
    cells_to_check = cells_to_check.loc[
        cells_to_check.distance_sq.le(assign_nearby_distance ** 2)
    ]
    for idx, cell in cells_to_check.iterrows():
        r1_cells.loc[idx, cell.alveolus] = True
        r1_cells.loc[idx, cell_type_field] = cell[cell_type_field]

    to_keep = r1_cells.loc[:, r1_cells.columns[:-3]].sum(axis=1).gt(0)
    r1_cells = r1_cells.loc[to_keep]
    # alveolus, cell_type, id
    result = [[], [], []]
    for alveolus in r1_cells.columns[:-3]:
        idx = r1_cells[alveolus].fillna(False)
        result[0] += [alveolus] * idx.sum()
        result[1] += r1_cells[cell_type_field][idx].tolist()
        result[2] += r1_cells.index[idx].tolist()
    r1_toll = pd.DataFrame({'alveolus': result[0], 'cell_type': result[1], 'cell_id': result[2]})
    return r1_toll

# Code from https://math.stackexchange.com/a/4079949
# SPDX-License-Identifier: CC0-1.0
# -*- coding: utf-8 -*-
from math import sqrt as _sqrt, sin as _sin, cos as _cos, atan2 as _atan2, pi as _pi, inf as _inf

class Point(tuple):
    """A simple 2D point or vector type

       Point(x, y)
       Point(point)
       Point(x=xcoord, y=ycoord)
       Point(r=radius, theta=angle_in_radians)"""

    def __new__(cls, *args, x=None, y=None, r=None, theta=None):
        if x is not None and y is not None:
            return tuple.__new__(cls, (float(x), float(y)))
        if r is not None and theta is not None:
            return tuple.__new__(cls, (float(r)*_cos(float(theta)), float(r)*_sin(float(theta))))
        if len(args) == 1 and isinstance(args[0], (list, tuple, range)) and len(args[0]) == 2:
            return tuple.__new__(cls, (float(args[0][0]), float(args[0][1])))
        if len(args) == 2:
            return tuple.__new__(cls, (float(args[0]), float(args[1])))
        raise ValueError("Invalid parameters to Point().")

    def __init__(self, *args, **kwargs):
        """Points are immutable"""
        pass

    @property
    def x(self):
        """Point.x: Point x coordinate"""
        return self[0]

    @property
    def y(self):
        """Point.y: Point y coordinate"""
        return self[1]

    @property
    def r(self):
        """Point.r: Point distance from origin"""
        return _sqrt(self[0]*self[0] + self[1]*self[1])

    @property
    def theta(self):
        """Point.theta: Angle in radians from point to positive x axis, with respect to origin"""
        return _atan2(self[1], self[0])

    @property
    def ccw(self):
        """Point.ccw: Point rotated 90 degrees counterclockwise around origin"""
        return tuple.__new__(self.__class__, (-self[1], self[0]))

    @property
    def cw(self):
        """Point.cw: Point rotated 90 degrees clockwise around origin"""
        return tuple.__new__(self.__class__, (self[1], -self[0]))

    @property
    def norm(self):
        """Point.norm: Euclidean norm (distance to origin)"""
        return _sqrt(self[0]*self[0] + self[1]*self[1])

    @property
    def normsqr(self):
        """Point.normsqr: Euclidean norm squared"""
        return self[0]*self[0] + self[1]*self[1]

    def dot(self, other):
        """A.dot(B): Dot product between two 2D vectors"""
        if not isinstance(other, Point):
            other = Point(other)
        return self[0]*other[0] + self[1]*other[1]

    def cross(self, other):
        """A.cross(B): The 2D analog of vector cross product A x B"""
        if not isinstance(other, Point):
            other = Point(other)
        return self[0]*other[1] - self[1]*other[0]

    def __bool__(self):
        """Point == True if it is not (0,0)"""
        return (self[0] != 0) or (self[1] != 0)

    def __abs__(self):
        """abs(Point): Euclidean distance from origin"""
        return _sqrt(self[0]*self[0] + self[1]*self[1])

    def __pos__(self):
        """+Point"""
        return tuple.__new__(self.__class__, (self[0], self[1]))

    def __neg__(self):
        """-Point"""
        return tuple.__new__(self.__class__, (-self[0], -self[1]))

    def __add__(self, other):
        """Point + Point"""
        if not isinstance(other, Point):
            other = Point(other)
        return tuple.__new__(self.__class__, (self[0]+other[0], self[1]+other[1]))
    def __radd__(self, other):
        """Point + Point"""
        if not isinstance(other, Point):
            other = Point(other)
        return tuple.__new__(self.__class__, (other[0]+self[0], other[1]+self[1]))
    def __iadd__(self, other):
        """Point += Point"""
        if not isinstance(other, Point):
            other = Point(other)
        return tuple.__new__(self.__class__, (self[0]+other[0], self[1]+other[1]))

    def __sub__(self, other):
        """Point + Point"""
        if not isinstance(other, Point):
            other = Point(other)
        return tuple.__new__(self.__class__, (self[0]-other[0], self[1]-other[1]))
    def __rsub__(self, other):
        """Point - Point"""
        if not isinstance(other, Point):
            other = Point(other)
        return tuple.__new__(self.__class__, (other[0]-self[0], other[1]-self[1]))
    def __isub__(self, other):
        """Point -= Point"""
        if not isinstance(other, Point):
            other = Point(other)
        return tuple.__new__(self.__class__, (self[0]-other[0], self[1]-other[1]))

    def __mul__(self, other):
        """Point * number"""
        if isinstance(other, (int, float)):
            return tuple.__new__(self.__class__, (self[0]*other, self[1]*other))
        return NotImplemented
    def __rmul__(self, other):
        """number * Point"""
        if isinstance(other, (int, float)):
            return tuple.__new__(self.__class__, (other*self[0], other*self[1]))
        return NotImplemented
    def __imul__(self, other):
        """Point *= number"""
        if isinstance(other, (int, float)):
            return tuple.__new__(self.__class__, (self[0]*other, self[1]*other))
        return NotImplemented

    def __truediv__(self, other):
        """Point / number"""
        if isinstance(other, (int, float)):
            return tuple.__new__(self.__class__, (self[0]/other, self[1]/other))
        return NotImplemented
    def __rtruediv__(self, other):
        """number / Point is invalid"""
        return NotImplemented
    def __itruediv__(self, other):
        """Point /= number"""
        if isinstance(other, (int, float)):
            return tuple.__new__(self.__class__, (self[0]/other, self[1]/other))
        return NotImplemented


class Polygon:
    """A 2D polygon class"""

    def __init__(self, points=[]):
        self._points = []
        self._iedges = None
        self.append(*points)

    def __len__(self):
        """len(Polygon): Number of points in polygon"""
        return len(self._points)

    def __getitem__(self, i):
        """Polygon[i]: Vertex i of polygon as a Point"""
        if isinstance(i, int):
            return self._points[i]
        else:
            raise TypeError("Vertex numbers must be integers, not %s" % str(type(i)))

    def __iter__(self):
        """Iterator over polygon points"""
        for p in self._points:
            yield p

    def aabb(self):
        """Returns the diagonal of the axis-aligned bounding box for the polygon"""
        if len(self._points) < 1:
            return None, None

        minX, minY = _inf, _inf
        maxX, maxY =-_inf,-_inf
        for p in self._points:
            minX, maxX = min(minX, p.x), max(p.x, maxX)
            minY, maxY = min(minY, p.y), max(p.y, maxY)

        return Point(minX,minY), Point(maxX,maxY)

    def append(self, *points):
        """Add one or more vertices to the polygon"""
        for p in points:
            if isinstance(p, Point):
                self._points.append(p)
            else:
                self._points.append(Point(p))
        if len(points) > 0:
            self._iedges = None

    def precalculate(self):
        """Precalculate iedge vectors, for faster stable calculations"""
        n = len(self._points)
        if n > 1:
            self._iedges = []
            pB = self._points[-1]
            for i in range(0, n):
                pA = pB
                pB = self._points[i]
                pAB = pB - pA
                DD = pAB.normsqr
                if DD > 0:
                    self._iedges.append(pAB/DD)
                else:
                    self._iedges.append(Point(0,0))
        elif n == 1:
            self._iedges = [ Point(0,0) ]
        else:
            self._iedges = None

    def perimeter_nearest_to(self, p):
        """Returns the point on the perimeter of the polygon closest to the specified point."""
        if not isinstance(p, Point):
            p = Point(p)

        n = len(self._points)
        if n > 1:
            nearestNormsqr = _inf
            nearest = None

            # Make sure the iedge vectors have been precalculated.
            if self._iedges is None:
                self.precalculate()

            pB = self._points[-1]
            for i in range(0, n):
                pA = pB
                pB = self._points[i]

                t = (p - pA).dot(self._iedges[i])
                if t <= 0:
                    q = pA
                elif t < 1:
                    q = (1-t)*pA + t*pB
                else:
                    q = pB

                qq = (q - p).normsqr
                if qq < nearestNormsqr:
                    nearest = q
                    nearestNormsqr = qq

        elif n == 1:
            nearest = self._points[0]
            nearestNormsqr = (nearest - p).normsqr

        else:
            nearest = None
            nearestNormsqr = _inf

        return nearest, nearestNormsqr
