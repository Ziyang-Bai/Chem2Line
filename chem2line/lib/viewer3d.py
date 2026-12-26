"""3D 分子查看器模块

提供基于 wxPython 的 3D 分子可视化功能，
支持球棍模型和比例模型两种显示方式。
"""

import wx
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

# 原子颜色映射（CPK 配色方案）
ATOM_COLORS = {
    "H": "#FFFFFF",
    "C": "#00FFFF",
    "N": "#0000FF",
    "O": "#FF0000",
    "F": "#00FF00",
    "Cl": "#00FF00",
    "Br": "#8B0000",
    "I": "#9400D3",
    "S": "#FFFF00",
    "P": "#FFA500",
}
DEFAULT_ATOM_COLOR = "#FF69B4"

# 范德华半径（单位：Å）
VDW_RADII = {
    "H": 1.2,
    "C": 1.7,
    "N": 1.55,
    "O": 1.52,
    "F": 1.47,
    "Cl": 1.75,
    "Br": 1.85,
    "I": 1.98,
    "S": 1.8,
    "P": 1.8,
}
DEFAULT_VDW_RADIUS = 1.5


def _get_atom_color(symbol: str) -> str:
    """获取原子的 CPK 颜色"""
    return ATOM_COLORS.get(symbol, DEFAULT_ATOM_COLOR)


def _get_vdw_radius(symbol: str) -> float:
    """获取原子的范德华半径"""
    return VDW_RADII.get(symbol, DEFAULT_VDW_RADIUS)


def _hex_to_wxcolour(hex_str: str, alpha: int = 255) -> wx.Colour:
    """将十六进制颜色字符串转换为 wx.Colour"""
    hex_str = hex_str.lstrip('#')
    if len(hex_str) == 6:
        return wx.Colour(int(hex_str[0:2], 16), int(hex_str[2:4], 16), int(hex_str[4:6], 16), alpha)
    return wx.Colour(255, 255, 255, alpha)


def _rotation_matrix(angle_x: float, angle_y: float, angle_z: float) -> np.ndarray:
    """
    计算组合旋转矩阵 (Y → X → Z 顺序)。

    :param angle_x: 绕 X 轴旋转角度（度）
    :param angle_y: 绕 Y 轴旋转角度（度）
    :param angle_z: 绕 Z 轴旋转角度（度）
    :return: 3x3 旋转矩阵
    """
    rx = np.radians(angle_x)
    ry = np.radians(angle_y)
    rz = np.radians(angle_z)

    Rx = np.array([
        [1, 0, 0],
        [0, np.cos(rx), -np.sin(rx)],
        [0, np.sin(rx), np.cos(rx)],
    ])
    Ry = np.array([
        [np.cos(ry), 0, np.sin(ry)],
        [0, 1, 0],
        [-np.sin(ry), 0, np.cos(ry)],
    ])
    Rz = np.array([
        [np.cos(rz), -np.sin(rz), 0],
        [np.sin(rz), np.cos(rz), 0],
        [0, 0, 1],
    ])

    return Rz @ Rx @ Ry


class MoleculeViewer(wx.Frame):
    """
    基于 wxPython 的 3D 分子查看器。

    支持：
    - 左键拖动旋转
    - 右键拖动平移
    - 滚轮缩放
    - Ctrl+滚轮调整透视
    - 球棍模型 / 比例模型切换
    - 在查看器内切换键角与几何构型显示
    """

    def __init__(self, parent=None, smiles: str = "C",
                 model_type: str = "ball_and_stick", lang_dict: dict = None,
                 show_bond_angles: bool = False, show_surface: bool = False):
        """
        :param parent: wxPython 父窗口
        :param smiles: 要显示的分子 SMILES
        :param model_type: 模型类型 ("ball_and_stick" 或 "space_filling")
        :param lang_dict: 语言字典
        :param show_bond_angles: 是否显示键角
        :param show_surface: 是否显示多面体几何构型
        """
        self.lang_dict = lang_dict or {}
        title = self.lang_dict.get("molecule_viewer_3d", "3D Molecule Viewer")
        super().__init__(parent, title=title, size=(760, 760))

        self.model_type = model_type
        self.show_bond_angles = show_bond_angles
        self.show_surface = show_surface

        # 视角参数
        self.angle_x = 0.0
        self.angle_y = 0.0
        self.angle_z = 0.0
        self.scale = 100.0
        self.perspective_d = 5.0

        # 摄像机平移
        self.cam_offset_x = 0.0
        self.cam_offset_y = 0.0

        # 鼠标状态
        self._last_x = 0
        self._last_y = 0
        self._last_pan_x = 0
        self._last_pan_y = 0

        # 分子数据
        self.atoms = None
        self.atom_info = []  # [(color, symbol), ...]
        self.bonds = []  # [(begin_idx, end_idx, bond_order), ...]
        self.atom_bonds = [] # [[neighbor_indices], ...]

        self._create_ui()
        self._bind_events()
        self._load_molecule(smiles)

    # ─── 控件 ───────────────────────────────────────────────

    def _create_ui(self):
        main_sizer = wx.BoxSizer(wx.VERTICAL)
        
        self.panel = wx.Panel(self)
        self.panel.SetBackgroundStyle(wx.BG_STYLE_PAINT)
        
        main_sizer.Add(self.panel, 1, wx.EXPAND | wx.ALL, 0)
        
        view_controls_sizer = wx.BoxSizer(wx.HORIZONTAL)

        def _t(key, default):
            return self.lang_dict.get(key) or default

        btn_zoom_in = wx.Button(self, label=_t("zoom_in", "缩放+"))
        btn_reset = wx.Button(self, label=_t("reset_view", "重置视角"))
        btn_zoom_out = wx.Button(self, label=_t("zoom_out", "缩放-"))
        btn_persp_inc = wx.Button(self, label=_t("perspective_increase", "透视+"))
        btn_persp_dec = wx.Button(self, label=_t("perspective_decrease", "透视-"))

        btn_zoom_in.Bind(wx.EVT_BUTTON, lambda e: self._zoom_in())
        btn_reset.Bind(wx.EVT_BUTTON, lambda e: self._reset_view())
        btn_zoom_out.Bind(wx.EVT_BUTTON, lambda e: self._zoom_out())
        btn_persp_inc.Bind(wx.EVT_BUTTON, lambda e: self._adjust_perspective(1))
        btn_persp_dec.Bind(wx.EVT_BUTTON, lambda e: self._adjust_perspective(-1))

        view_controls_sizer.Add(btn_zoom_in, 0, wx.ALL, 5)
        view_controls_sizer.Add(btn_reset, 0, wx.ALL, 5)
        view_controls_sizer.Add(btn_zoom_out, 0, wx.ALL, 5)
        view_controls_sizer.Add(btn_persp_inc, 0, wx.ALL, 5)
        view_controls_sizer.Add(btn_persp_dec, 0, wx.ALL, 5)

        display_controls_sizer = wx.BoxSizer(wx.HORIZONTAL)
        display_controls_sizer.Add(
            wx.StaticText(self, label=_t("display_options", "显示选项：")),
            0, wx.ALIGN_CENTER_VERTICAL | wx.RIGHT, 6
        )
        self.model_choice = wx.Choice(
            self,
            choices=[
                _t("ball_and_stick", "球棍模型"),
                _t("space_filling", "比例模型"),
            ],
        )
        self.model_choice.SetSelection(1 if self.model_type == "space_filling" else 0)
        self.bond_angles_checkbox = wx.CheckBox(
            self, label=_t("show_bond_angles", "显示键角")
        )
        self.bond_angles_checkbox.SetValue(self.show_bond_angles)
        self.surface_checkbox = wx.CheckBox(
            self, label=_t("show_surface", "显示几何构型")
        )
        self.surface_checkbox.SetValue(self.show_surface)

        self.model_choice.Bind(wx.EVT_CHOICE, self._on_display_options_changed)
        self.bond_angles_checkbox.Bind(wx.EVT_CHECKBOX, self._on_display_options_changed)
        self.surface_checkbox.Bind(wx.EVT_CHECKBOX, self._on_display_options_changed)

        display_controls_sizer.Add(self.model_choice, 0, wx.RIGHT, 12)
        display_controls_sizer.Add(self.bond_angles_checkbox, 0, wx.ALIGN_CENTER_VERTICAL | wx.RIGHT, 12)
        display_controls_sizer.Add(self.surface_checkbox, 0, wx.ALIGN_CENTER_VERTICAL)

        main_sizer.Add(view_controls_sizer, 0, wx.ALIGN_CENTER | wx.TOP, 5)
        main_sizer.Add(display_controls_sizer, 0, wx.ALIGN_CENTER | wx.ALL, 5)

        self.SetSizer(main_sizer)

    def _bind_events(self):
        self.panel.Bind(wx.EVT_PAINT, self._on_paint)
        self.panel.Bind(wx.EVT_SIZE, self._on_size)
        self.panel.Bind(wx.EVT_LEFT_DOWN, self._on_drag_start)
        self.panel.Bind(wx.EVT_RIGHT_DOWN, self._on_pan_start)
        self.panel.Bind(wx.EVT_MOTION, self._on_motion)
        self.panel.Bind(wx.EVT_MOUSEWHEEL, self._on_mousewheel)

    # ─── 分子加载 ─────────────────────────────────────────────

    def _load_molecule(self, smiles: str):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"无效的 SMILES 字符串: {smiles}")

        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, randomSeed=42)
        AllChem.MMFFOptimizeMolecule(mol)

        conf = mol.GetConformer()
        self.atoms = np.array([
            conf.GetAtomPosition(i) for i in range(mol.GetNumAtoms())
        ])
        self.atom_info = [
            (_get_atom_color(atom.GetSymbol()), atom.GetSymbol())
            for atom in mol.GetAtoms()
        ]
        self.bonds = [
            (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), bond.GetBondTypeAsDouble())
            for bond in mol.GetBonds()
        ]
        self.atom_bonds = [[] for _ in range(mol.GetNumAtoms())]
        for b, e, _ in self.bonds:
            self.atom_bonds[b].append(e)
            self.atom_bonds[e].append(b)

    # ─── 视角控制 ─────────────────────────────────────────────

    def _reset_view(self):
        self.angle_x = self.angle_y = self.angle_z = 0.0
        self.scale = 100.0
        self.perspective_d = 5.0
        self.cam_offset_x = self.cam_offset_y = 0.0
        self.panel.Refresh()

    def _zoom_in(self):
        self.scale = min(500, self.scale + 10)
        self.panel.Refresh()

    def _zoom_out(self):
        self.scale = max(50, self.scale - 10)
        self.panel.Refresh()

    def _adjust_perspective(self, delta: float):
        self.perspective_d = max(1, min(20, self.perspective_d + delta))
        self.panel.Refresh()

    def _on_display_options_changed(self, event):
        """应用查看器内的显示选项并立即重绘。"""
        self.model_type = (
            "space_filling" if self.model_choice.GetSelection() == 1
            else "ball_and_stick"
        )
        self.show_bond_angles = self.bond_angles_checkbox.GetValue()
        self.show_surface = self.surface_checkbox.GetValue()
        self.panel.Refresh()
        if event is not None:
            event.Skip()

    # ─── 鼠标事件 ─────────────────────────────────────────────

    def _on_size(self, event):
        self.panel.Refresh()
        event.Skip()

    def _on_drag_start(self, event):
        self._last_x = event.GetX()
        self._last_y = event.GetY()
        event.Skip()

    def _on_pan_start(self, event):
        self._last_pan_x = event.GetX()
        self._last_pan_y = event.GetY()
        event.Skip()

    def _on_motion(self, event):
        if event.Dragging() and event.LeftIsDown():
            dx = event.GetX() - self._last_x
            dy = event.GetY() - self._last_y
            self.angle_y += dx * 0.5
            self.angle_x -= dy * 0.5
            self._last_x = event.GetX()
            self._last_y = event.GetY()
            self.panel.Refresh()
        elif event.Dragging() and event.RightIsDown():
            dx = event.GetX() - self._last_pan_x
            dy = event.GetY() - self._last_pan_y
            self.cam_offset_x += dx
            self.cam_offset_y += dy
            self._last_pan_x = event.GetX()
            self._last_pan_y = event.GetY()
            self.panel.Refresh()
        event.Skip()

    def _on_mousewheel(self, event):
        rotation = event.GetWheelRotation()
        if event.ControlDown():
            delta = 0.5 if rotation > 0 else -0.5
            self.perspective_d = max(1, min(20, self.perspective_d + delta))
        else:
            delta = 10 if rotation > 0 else -10
            self.scale = max(10, min(1000, self.scale + delta))
        self.panel.Refresh()

    # ─── 渲染 ─────────────────────────────────────────────────

    def _project(self, x: float, y: float, z: float, width: int, height: int):
        """透视投影 + 画布坐标转换"""
        factor = self.perspective_d / (self.perspective_d - z)
        cx = x * factor * self.scale + width / 2 + self.cam_offset_x
        cy = -y * factor * self.scale + height / 2 + self.cam_offset_y
        return cx, cy, factor

    def _on_paint(self, event):
        dc = wx.AutoBufferedPaintDC(self.panel)
        dc.SetBackground(wx.Brush(wx.BLACK))
        dc.Clear()
        
        gc = wx.GraphicsContext.Create(dc)
        if gc is None:
            return

        if self.atoms is None:
            return
            
        width, height = self.panel.GetClientSize()

        rot = _rotation_matrix(self.angle_x, self.angle_y, self.angle_z)
        coords = self.atoms @ rot.T

        # 比例模型缩放
        if self.model_type == "space_filling":
            coords = coords * 0.2

        # 绘制键（球棍模型）
        if self.model_type == "ball_and_stick":
            self._render_bonds(gc, coords, width, height)

        # 绘制构型多面体表面
        if self.show_surface:
            self._render_surface(gc, coords, width, height)

        # 绘制原子
        self._render_atoms(gc, coords, width, height)
        
        # 绘制键角
        if self.show_bond_angles:
            self._render_bond_angles(gc, coords, width, height)

        # 方向立方体
        self._render_direction_cube(gc, rot, width, height)

    def _render_surface(self, gc: wx.GraphicsContext, coords: np.ndarray, width: int, height: int):
        """绘制中心原子的配位多面体，并以深度顺序填充可见面。"""
        faces = []
        for center_idx, neighbors in enumerate(self.atom_bonds):
            if len(neighbors) < 3:
                continue

            for first in range(len(neighbors) - 2):
                for second in range(first + 1, len(neighbors) - 1):
                    for third in range(second + 1, len(neighbors)):
                        points = (
                            coords[neighbors[first]],
                            coords[neighbors[second]],
                            coords[neighbors[third]],
                        )
                        depth = sum(point[2] for point in points) / 3
                        faces.append((depth, center_idx, points))

        for _, center_idx, points in sorted(faces, key=lambda face: face[0]):
            color_hex = self.atom_info[center_idx][0]
            fill_color = _hex_to_wxcolour(color_hex, 96)
            edge_color = _hex_to_wxcolour(color_hex, 220)
            gc.SetBrush(gc.CreateBrush(wx.Brush(fill_color)))
            gc.SetPen(gc.CreatePen(wx.GraphicsPenInfo(edge_color).Width(2)))

            projected = [
                self._project(*point, width, height)[:2]
                for point in points
            ]
            path = gc.CreatePath()
            path.MoveToPoint(*projected[0])
            path.AddLineToPoint(*projected[1])
            path.AddLineToPoint(*projected[2])
            path.CloseSubpath()
            gc.DrawPath(path)

    def _render_bond_angles(self, gc: wx.GraphicsContext, coords: np.ndarray, width: int, height: int):
        """绘制键角弧线与数值"""
        font = gc.CreateFont(wx.Font(10, wx.FONTFAMILY_SWISS, wx.FONTSTYLE_NORMAL, wx.FONTWEIGHT_BOLD), wx.YELLOW)
        gc.SetFont(font)
        
        pen = gc.CreatePen(wx.GraphicsPenInfo(wx.YELLOW).Width(2))
        gc.SetPen(pen)

        for i in range(len(coords)):
            neighbors = self.atom_bonds[i]
            if len(neighbors) >= 2:
                for j in range(len(neighbors)):
                    for k in range(j + 1, len(neighbors)):
                        n1 = neighbors[j]
                        n2 = neighbors[k]
                        
                        v1 = self.atoms[n1] - self.atoms[i]
                        v2 = self.atoms[n2] - self.atoms[i]
                        
                        norm_v1 = np.linalg.norm(v1)
                        norm_v2 = np.linalg.norm(v2)
                        if norm_v1 < 1e-6 or norm_v2 < 1e-6:
                            continue
                            
                        v1_u = v1 / norm_v1
                        v2_u = v2 / norm_v2
                        
                        dot_product = np.clip(np.dot(v1_u, v2_u), -1.0, 1.0)
                        angle_rad = np.arccos(dot_product)
                        angle_deg = int(np.round(np.degrees(angle_rad)))
                        
                        if angle_deg > 10:
                            # 计算标签位置
                            dir_vec = (v1_u + v2_u)
                            norm_dir = np.linalg.norm(dir_vec)
                            if norm_dir > 1e-6:
                                dir_vec = dir_vec / norm_dir
                            else:
                                # v1 and v2 are completely opposite (180 deg)
                                # use an arbitrary orthogonal vector
                                perp = np.array([-v1_u[1], v1_u[0], 0])
                                if np.linalg.norm(perp) < 1e-6:
                                    perp = np.array([0, -v1_u[2], v1_u[1]])
                                dir_vec = perp / np.linalg.norm(perp)
                                
                            label_pos_3d = self.atoms[i] + dir_vec * 1.2
                            rot = _rotation_matrix(self.angle_x, self.angle_y, self.angle_z)
                            label_coords = label_pos_3d @ rot.T
                            
                            if self.model_type == "space_filling":
                                label_coords = label_coords * 0.2
                                
                            cx, cy, _ = self._project(*label_coords, width, height)
                            
                            text = f"{angle_deg}°"
                            extent = gc.GetTextExtent(text)
                            tw, th = extent[0], extent[1]
                            gc.DrawText(text, cx - tw/2, cy - th/2)
                            
                            # 绘制弧线 (将3D弧线投影到2D)
                            arc_radius = 0.8
                            normal = np.cross(v1, v2)
                            norm_n = np.linalg.norm(normal)
                            if norm_n > 1e-6:
                                normal = normal / norm_n
                                arc_points_2d = []
                                steps = 15
                                for step in range(steps + 1):
                                    a = (step / steps) * angle_rad
                                    # 罗德里格旋转公式
                                    cos_a = np.cos(a)
                                    sin_a = np.sin(a)
                                    p_3d = v1_u * cos_a + np.cross(normal, v1_u) * sin_a + normal * np.dot(normal, v1_u) * (1 - cos_a)
                                    arc_pos_3d = self.atoms[i] + p_3d * arc_radius
                                    arc_coords = arc_pos_3d @ rot.T
                                    if self.model_type == "space_filling":
                                        arc_coords = arc_coords * 0.2
                                    arc_cx, arc_cy, _ = self._project(*arc_coords, width, height)
                                    arc_points_2d.append((arc_cx, arc_cy))
                                    
                                if len(arc_points_2d) >= 2:
                                    path = gc.CreatePath()
                                    path.MoveToPoint(arc_points_2d[0][0], arc_points_2d[0][1])
                                    for px, py in arc_points_2d[1:]:
                                        path.AddLineToPoint(px, py)
                                    gc.StrokePath(path)

    def _render_bonds(self, gc: wx.GraphicsContext, coords: np.ndarray, width: int, height: int):
        sorted_bonds = sorted(
            self.bonds, key=lambda b: (coords[b[0], 2] + coords[b[1], 2]) / 2
        )
        
        pen = gc.CreatePen(wx.GraphicsPenInfo(_hex_to_wxcolour("#404040")).Width(2))
        gc.SetPen(pen)

        for begin, end, bond_type in sorted_bonds:
            cx1, cy1, _ = self._project(*coords[begin], width, height)
            cx2, cy2, _ = self._project(*coords[end], width, height)

            if bond_type == 2:
                dx = cx2 - cx1
                dy = cy2 - cy1
                length = max((dx ** 2 + dy ** 2) ** 0.5, 1e-6)
                ox = -dy / length * 4
                oy = dx / length * 4
                
                path = gc.CreatePath()
                path.MoveToPoint(cx1 + ox, cy1 + oy)
                path.AddLineToPoint(cx2 + ox, cy2 + oy)
                path.MoveToPoint(cx1 - ox, cy1 - oy)
                path.AddLineToPoint(cx2 - ox, cy2 - oy)
                gc.StrokePath(path)
            elif bond_type == 3:
                dx = cx2 - cx1
                dy = cy2 - cy1
                length = max((dx ** 2 + dy ** 2) ** 0.5, 1e-6)
                ox = -dy / length * 4
                oy = dx / length * 4
                
                path = gc.CreatePath()
                path.MoveToPoint(cx1, cy1)
                path.AddLineToPoint(cx2, cy2)
                path.MoveToPoint(cx1 + ox, cy1 + oy)
                path.AddLineToPoint(cx2 + ox, cy2 + oy)
                path.MoveToPoint(cx1 - ox, cy1 - oy)
                path.AddLineToPoint(cx2 - ox, cy2 - oy)
                gc.StrokePath(path)
            else:
                gc.StrokeLine(cx1, cy1, cx2, cy2)

    def _render_atoms(self, gc: wx.GraphicsContext, coords: np.ndarray, width: int, height: int):
        sorted_indices = np.argsort(coords[:, 2])
        
        pen = gc.CreatePen(wx.TRANSPARENT_PEN)
        gc.SetPen(pen)

        for i in sorted_indices:
            x, y, z = coords[i]
            cx, cy, factor = self._project(x, y, z, width, height)

            if self.model_type == "ball_and_stick":
                atom_size = max(3, 8 * factor)
            else:
                symbol = self.atom_info[i][1]
                atom_size = _get_vdw_radius(symbol) * self.scale / 10

            color_hex = self.atom_info[i][0]
            brush = gc.CreateBrush(wx.Brush(_hex_to_wxcolour(color_hex)))
            gc.SetBrush(brush)
            gc.DrawEllipse(cx - atom_size, cy - atom_size, atom_size * 2, atom_size * 2)

    def _render_direction_cube(self, gc: wx.GraphicsContext, rotation_matrix: np.ndarray, width: int, height: int):
        """在右上角绘制方向指示立方体"""
        size = 50
        margin = 10
        center_x = width - size - margin
        center_y = margin + size

        vertices = np.array([
            [-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
            [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1],
        ]) * (size / 2)

        rotated = vertices @ rotation_matrix.T
        projected = [(v[0] + center_x, -v[1] + center_y) for v in rotated]

        edges = [
            (0, 1), (1, 2), (2, 3), (3, 0),
            (4, 5), (5, 6), (6, 7), (7, 4),
            (0, 4), (1, 5), (2, 6), (3, 7),
        ]
        
        pen = gc.CreatePen(wx.GraphicsPenInfo(wx.WHITE).Width(1))
        gc.SetPen(pen)
        
        path = gc.CreatePath()
        for start, end in edges:
            x1, y1 = projected[start]
            x2, y2 = projected[end]
            path.MoveToPoint(x1, y1)
            path.AddLineToPoint(x2, y2)
        gc.StrokePath(path)
