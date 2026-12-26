"""Chem2Line - 桌面 GUI 入口

将化学式或 SMILES 转换为键线式图像的图形界面工具。
"""

import os
import sys
import threading
import traceback
import wx

from rdkit import Chem
from rdkit.Chem import Draw

from chem2line.lib.version import VERSION, CORE_VERSION, DEVELOPER, DATE, APP_NAME, REPOSITORY
from chem2line.lib.config import load_config, save_config
from chem2line.lib.i18n import load_language, get_text
from chem2line.lib.database import load_smiles_database, get_smiles_options, get_database_info, query_pubchem_smiles
from chem2line.lib.chemistry import formula_to_bondline, overlay_force_field, analyze_molecule
from chem2line.lib.history import (
    load_history, save_history, add_to_history as _add_to_history, clear_history,
)
from chem2line.lib.viewer3d import MoleculeViewer
from chem2line.lib.debug import enable_debug_mode

# 获取当前脚本所在目录，用于解析资源路径
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
def get_res_path(*paths):
    return os.path.join(BASE_DIR, *paths)

def pil_to_wx(pil_image):
    """将 PIL Image 转换为 wx.Bitmap"""
    if pil_image.mode == "RGBA":
        image = wx.Image(*pil_image.size)
        image.SetData(pil_image.convert("RGB").tobytes())
        image.SetAlpha(pil_image.convert("RGBA").tobytes()[3::4])
    else:
        image = wx.Image(*pil_image.size)
        image.SetData(pil_image.convert("RGB").tobytes())
    return wx.Bitmap(image)


class ExceptionDialog(wx.Dialog):
    """全局异常捕获弹窗"""
    def __init__(self, parent, title, msg, traceback_str):
        super().__init__(parent, title=title, size=(600, 400), style=wx.DEFAULT_DIALOG_STYLE | wx.RESIZE_BORDER)
        
        icon_path = get_res_path("lib", "media", "nctl.ico")
        if os.path.exists(icon_path):
            self.SetIcon(wx.Icon(icon_path, wx.BITMAP_TYPE_ICO))
            
        panel = wx.Panel(self)
        vbox = wx.BoxSizer(wx.VERTICAL)
        
        label = wx.StaticText(panel, label=msg)
        label.SetFont(wx.Font(10, wx.FONTFAMILY_DEFAULT, wx.FONTSTYLE_NORMAL, wx.FONTWEIGHT_BOLD))
        vbox.Add(label, 0, wx.ALL, 10)
        
        tc = wx.TextCtrl(panel, style=wx.TE_MULTILINE | wx.TE_READONLY | wx.HSCROLL)
        tc.SetValue(traceback_str)
        # 使用等宽字体显示报错信息
        tc.SetFont(wx.Font(10, wx.FONTFAMILY_TELETYPE, wx.FONTSTYLE_NORMAL, wx.FONTWEIGHT_NORMAL))
        vbox.Add(tc, 1, wx.EXPAND | wx.LEFT | wx.RIGHT, 10)
        
        btn_box = wx.BoxSizer(wx.HORIZONTAL)
        copy_btn = wx.Button(panel, label="复制详细信息")
        close_btn = wx.Button(panel, wx.ID_CLOSE, label="关闭")
        
        self.Bind(wx.EVT_BUTTON, lambda e: self._on_copy(traceback_str), copy_btn)
        self.Bind(wx.EVT_BUTTON, lambda e: self.EndModal(wx.ID_CLOSE), close_btn)
        
        btn_box.Add(copy_btn, 0, wx.ALL, 5)
        btn_box.Add(close_btn, 0, wx.ALL, 5)
        vbox.Add(btn_box, 0, wx.ALIGN_CENTER | wx.ALL, 10)
        
        panel.SetSizer(vbox)
        
    def _on_copy(self, text):
        if wx.TheClipboard.Open():
            wx.TheClipboard.SetData(wx.TextDataObject(text))
            wx.TheClipboard.Close()
            wx.MessageBox("错误信息已复制到剪贴板。", "成功", wx.OK | wx.ICON_INFORMATION)


class LoadingDialog(wx.Dialog):
    """后台加载数据库时的进度弹窗"""
    def __init__(self, parent, title, message):
        super().__init__(parent, title=title, size=(300, 150), style=wx.CAPTION | wx.FRAME_NO_TASKBAR)
        icon_path = get_res_path("lib", "media", "nctl.ico")
        if os.path.exists(icon_path):
            self.SetIcon(wx.Icon(icon_path, wx.BITMAP_TYPE_ICO))
        
        panel = wx.Panel(self)
        vbox = wx.BoxSizer(wx.VERTICAL)
        label = wx.StaticText(panel, label=message)
        label.SetFont(wx.Font(12, wx.FONTFAMILY_DEFAULT, wx.FONTSTYLE_NORMAL, wx.FONTWEIGHT_NORMAL))
        vbox.Add(label, 0, wx.ALIGN_CENTER | wx.TOP | wx.BOTTOM, 15)
        
        self.gauge = wx.Gauge(panel, range=100, size=(250, -1), style=wx.GA_HORIZONTAL)
        vbox.Add(self.gauge, 0, wx.ALIGN_CENTER | wx.BOTTOM, 15)
        panel.SetSizer(vbox)
        
        self.timer = wx.Timer(self)
        self.Bind(wx.EVT_TIMER, self.OnTimer, self.timer)
        self.timer.Start(50)
        
    def OnTimer(self, event):
        self.gauge.Pulse()

    def CloseDialog(self):
        self.timer.Stop()
        self.EndModal(wx.ID_OK)


class SmilesSelectionDialog(wx.Dialog):
    """当有多个 SMILES 匹配时，弹窗让用户选择"""
    def __init__(self, parent, smiles_list, lang_dict):
        super().__init__(parent, title=f"{APP_NAME} - {get_text(lang_dict, 'select_smiles_title', '选择 SMILES')}", size=(600, 400), style=wx.DEFAULT_DIALOG_STYLE | wx.RESIZE_BORDER)
        self.selected_smiles = ""
        self.lang = lang_dict
        
        icon_path = get_res_path("lib", "media", "nctl.ico")
        if os.path.exists(icon_path):
            self.SetIcon(wx.Icon(icon_path, wx.BITMAP_TYPE_ICO))
            
        panel = wx.Panel(self)
        vbox = wx.BoxSizer(wx.VERTICAL)
        
        self.scrolled_window = wx.ScrolledWindow(panel, style=wx.VSCROLL)
        self.scrolled_window.SetScrollRate(5, 5)
        scroll_sizer = wx.BoxSizer(wx.VERTICAL)
        
        for smiles in smiles_list:
            try:
                img = formula_to_bondline(smiles)
                bitmap = pil_to_wx(img)
                
                item_sizer = wx.BoxSizer(wx.VERTICAL)
                bmp_btn = wx.BitmapButton(self.scrolled_window, bitmap=bitmap)
                bmp_btn.Bind(wx.EVT_BUTTON, lambda e, s=smiles: self._on_select(s))
                
                label = wx.StaticText(self.scrolled_window, label=smiles)
                
                item_sizer.Add(bmp_btn, 0, wx.ALIGN_CENTER | wx.ALL, 5)
                item_sizer.Add(label, 0, wx.ALIGN_CENTER | wx.BOTTOM, 10)
                scroll_sizer.Add(item_sizer, 0, wx.EXPAND | wx.ALL, 5)
            except Exception as e:
                err_label = wx.StaticText(self.scrolled_window, label=f"{get_text(self.lang, 'error_loading_smiles', '无法加载')} {smiles}: {e}")
                scroll_sizer.Add(err_label, 0, wx.ALIGN_CENTER | wx.ALL, 5)
                
        self.scrolled_window.SetSizer(scroll_sizer)
        vbox.Add(self.scrolled_window, 1, wx.EXPAND | wx.ALL, 0)
        panel.SetSizer(vbox)
        
    def _on_select(self, smiles):
        self.selected_smiles = smiles
        self.EndModal(wx.ID_OK)


class HistoryDialog(wx.Dialog):
    """历史记录查看弹窗"""
    def __init__(self, parent, history, lang_dict):
        super().__init__(parent, title=get_text(lang_dict, "history_title", "历史记录"), size=(600, 400), style=wx.DEFAULT_DIALOG_STYLE | wx.RESIZE_BORDER)
        self.history = history
        self.lang = lang_dict
        self.parent_win = parent
        
        icon_path = get_res_path("lib", "media", "nctl.ico")
        if os.path.exists(icon_path):
            self.SetIcon(wx.Icon(icon_path, wx.BITMAP_TYPE_ICO))
            
        panel = wx.Panel(self)
        vbox = wx.BoxSizer(wx.VERTICAL)
        
        self.list_ctrl = wx.ListCtrl(panel, style=wx.LC_REPORT | wx.BORDER_SUNKEN)
        self.list_ctrl.InsertColumn(0, get_text(self.lang, "timestamp", "时间戳"), width=150)
        self.list_ctrl.InsertColumn(1, get_text(self.lang, "input_text", "输入文本"), width=150)
        self.list_ctrl.InsertColumn(2, "SMILES", width=250)
        
        self._populate_list()
        vbox.Add(self.list_ctrl, 1, wx.EXPAND | wx.ALL, 10)
        
        btn_sizer = wx.BoxSizer(wx.HORIZONTAL)
        del_btn = wx.Button(panel, label=get_text(self.lang, "delete", "删除"))
        clear_btn = wx.Button(panel, label=get_text(self.lang, "clear_history", "清空历史记录"))
        
        del_btn.Bind(wx.EVT_BUTTON, self._on_delete)
        clear_btn.Bind(wx.EVT_BUTTON, self._on_clear)
        
        btn_sizer.Add(del_btn, 0, wx.ALL, 5)
        btn_sizer.Add(clear_btn, 0, wx.ALL, 5)
        vbox.Add(btn_sizer, 0, wx.ALIGN_CENTER | wx.BOTTOM, 10)
        
        panel.SetSizer(vbox)

    def _populate_list(self):
        self.list_ctrl.DeleteAllItems()
        for idx, entry in enumerate(self.history):
            self.list_ctrl.InsertItem(idx, entry["timestamp"])
            self.list_ctrl.SetItem(idx, 1, entry["input_text"])
            self.list_ctrl.SetItem(idx, 2, entry["smiles"])

    def _on_delete(self, event):
        item = self.list_ctrl.GetFirstSelected()
        if item == -1:
            return
        items_to_del = []
        while item != -1:
            items_to_del.append(item)
            item = self.list_ctrl.GetNextSelected(item)
        
        for i in reversed(items_to_del):
            timestamp = self.list_ctrl.GetItemText(i, 0)
            input_text = self.list_ctrl.GetItemText(i, 1)
            smiles = self.list_ctrl.GetItemText(i, 2)
            
            to_del = next((e for e in self.history if e["timestamp"] == timestamp and e["input_text"] == input_text and e["smiles"] == smiles), None)
            if to_del:
                self.history.remove(to_del)
                
        save_history(self.history)
        self._populate_list()
        if hasattr(self.parent_win, "_update_history_menu"):
            self.parent_win._update_history_menu()

    def _on_clear(self, event):
        self.history = clear_history()
        self.parent_win.history = self.history
        self._populate_list()
        if hasattr(self.parent_win, "_update_history_menu"):
            self.parent_win._update_history_menu()


class MoleculeAnalysisDialog(wx.Dialog):
    """使用表格展示分子结构和常用药物化学性质。"""
    def __init__(self, parent, properties, lang_dict):
        title = get_text(lang_dict, "molecule_analysis", "分子分析")
        super().__init__(
            parent,
            title=f"{APP_NAME} - {title}",
            size=(680, 620),
            style=wx.DEFAULT_DIALOG_STYLE | wx.RESIZE_BORDER,
        )
        self.properties = properties
        self.lang = lang_dict

        panel = wx.Panel(self)
        vbox = wx.BoxSizer(wx.VERTICAL)

        summary = wx.StaticText(
            panel,
            label=get_text(
                self.lang,
                "analysis_summary",
                "结构、组成与常用药物化学描述符",
            ),
        )
        summary.SetFont(
            wx.Font(
                11,
                wx.FONTFAMILY_DEFAULT,
                wx.FONTSTYLE_NORMAL,
                wx.FONTWEIGHT_BOLD,
            )
        )
        vbox.Add(summary, 0, wx.ALL, 10)

        self.list_ctrl = wx.ListCtrl(
            panel, style=wx.LC_REPORT | wx.BORDER_SUNKEN
        )
        self.list_ctrl.InsertColumn(
            0, get_text(self.lang, "property_name", "属性"), width=260
        )
        self.list_ctrl.InsertColumn(
            1, get_text(self.lang, "property_value", "数值"), width=360
        )
        for index, (name, value) in enumerate(properties.items()):
            self.list_ctrl.InsertItem(index, str(name))
            self.list_ctrl.SetItem(index, 1, str(value))

        vbox.Add(self.list_ctrl, 1, wx.EXPAND | wx.LEFT | wx.RIGHT, 10)

        button_sizer = wx.BoxSizer(wx.HORIZONTAL)
        copy_btn = wx.Button(
            panel,
            label=get_text(self.lang, "copy_analysis", "复制分析结果"),
        )
        close_btn = wx.Button(
            panel,
            wx.ID_CLOSE,
            label=get_text(self.lang, "close", "关闭"),
        )
        copy_btn.Bind(wx.EVT_BUTTON, self._on_copy)
        close_btn.Bind(wx.EVT_BUTTON, lambda event: self.EndModal(wx.ID_CLOSE))
        button_sizer.Add(copy_btn, 0, wx.ALL, 5)
        button_sizer.Add(close_btn, 0, wx.ALL, 5)
        vbox.Add(button_sizer, 0, wx.ALIGN_CENTER | wx.ALL, 5)

        panel.SetSizer(vbox)

    def _on_copy(self, event):
        text = "\n".join(
            f"{name}\t{value}" for name, value in self.properties.items()
        )
        if wx.TheClipboard.Open():
            wx.TheClipboard.SetData(wx.TextDataObject(text))
            wx.TheClipboard.Close()



class ConfigDialog(wx.Dialog):
    """配置弹窗"""
    def __init__(self, parent, config, lang_dict):
        super().__init__(parent, title=get_text(lang_dict, "config_title", "配置"), size=(400, 350))
        self.config = config
        self.lang = lang_dict
        self.parent_win = parent
        
        icon_path = get_res_path("lib", "media", "nctl.ico")
        if os.path.exists(icon_path):
            self.SetIcon(wx.Icon(icon_path, wx.BITMAP_TYPE_ICO))
            
        panel = wx.Panel(self)
        vbox = wx.BoxSizer(wx.VERTICAL)
        
        wx.StaticText(panel, label=get_text(self.lang, "select_language", "选择语言：")).SetFont(wx.Font(12, wx.FONTFAMILY_DEFAULT, wx.FONTSTYLE_NORMAL, wx.FONTWEIGHT_NORMAL))
        self.available_langs = self.config.get("available_languages", ["zh_cn", "en_us"])
        self.lang_names = [load_language(l).get("language_name", l) for l in self.available_langs]
        
        current_lang = self.config.get("language", "zh_cn")
        current_lang_name = load_language(current_lang).get("language_name", current_lang)
        
        self.lang_cb = wx.ComboBox(panel, choices=self.lang_names, style=wx.CB_READONLY)
        if current_lang_name in self.lang_names:
            self.lang_cb.SetSelection(self.lang_names.index(current_lang_name))
        vbox.Add(self.lang_cb, 0, wx.ALL | wx.EXPAND, 5)
        
        wx.StaticText(panel, label=get_text(self.lang, "select_database", "选择默认数据库：")).SetFont(wx.Font(12, wx.FONTFAMILY_DEFAULT, wx.FONTSTYLE_NORMAL, wx.FONTWEIGHT_NORMAL))
        db_dir = get_res_path("lib", "db")
        db_files = [f for f in os.listdir(db_dir) if f.endswith(".xml")] if os.path.exists(db_dir) else []
        self.db_cb = wx.ComboBox(panel, choices=db_files, style=wx.CB_READONLY)
        db_basename = os.path.basename(self.parent_win.database_path) if self.parent_win.database_path else ""
        if db_basename in db_files:
            self.db_cb.SetSelection(db_files.index(db_basename))
        elif db_files:
            self.db_cb.SetSelection(0)
        vbox.Add(self.db_cb, 0, wx.ALL | wx.EXPAND, 5)
        
        self.record_chk = wx.CheckBox(panel, label=get_text(self.lang, "record_history", "记录历史记录"))
        self.record_chk.SetValue(self.config.get("record_history", True))
        vbox.Add(self.record_chk, 0, wx.ALL, 5)
        
        wx.StaticText(panel, label=get_text(self.lang, "select_3d_model", "选择3D模型：")).SetFont(wx.Font(12, wx.FONTFAMILY_DEFAULT, wx.FONTSTYLE_NORMAL, wx.FONTWEIGHT_NORMAL))
        self.model_cb = wx.ComboBox(panel, choices=["ball_and_stick", "space_filling"], style=wx.CB_READONLY)
        self.model_cb.SetValue(self.config.get("default_3d_model", "ball_and_stick"))
        vbox.Add(self.model_cb, 0, wx.ALL | wx.EXPAND, 5)
        
        save_btn = wx.Button(panel, label=get_text(self.lang, "save_button", "保存"))
        save_btn.Bind(wx.EVT_BUTTON, self._on_save)
        vbox.Add(save_btn, 0, wx.ALIGN_CENTER | wx.TOP, 15)
        
        panel.SetSizer(vbox)

    def _on_save(self, event):
        idx = self.lang_cb.GetSelection()
        if idx != wx.NOT_FOUND:
            self.config["language"] = self.available_langs[idx]
            
        self.config["default_database"] = get_res_path("lib", "db", self.db_cb.GetValue())
        self.config["record_history"] = self.record_chk.GetValue()
        self.config["default_3d_model"] = self.model_cb.GetValue()
        
        save_config(self.config)
        wx.MessageBox(
            get_text(self.lang, "config_saved_message", "配置已保存，请重启应用以应用更改。"),
            get_text(self.lang, "config_saved_title", "配置已保存"),
            wx.OK | wx.ICON_INFORMATION
        )
        self.EndModal(wx.ID_OK)


class AboutDialog(wx.Dialog):
    """关于弹窗"""
    def __init__(self, parent, lang_dict):
        super().__init__(parent, title=f"{APP_NAME} - {get_text(lang_dict, 'about_developer_title', '关于开发者')}", size=(300, 400))
        icon_path = get_res_path("lib", "media", "nctl.ico")
        if os.path.exists(icon_path):
            self.SetIcon(wx.Icon(icon_path, wx.BITMAP_TYPE_ICO))
            
        panel = wx.Panel(self)
        vbox = wx.BoxSizer(wx.VERTICAL)
        
        img_path = get_res_path("lib", "media", "chem2line.png")
        if os.path.exists(img_path):
            try:
                bmp = wx.Bitmap(img_path, wx.BITMAP_TYPE_ANY)
                bmp_ctrl = wx.StaticBitmap(panel, bitmap=bmp)
                vbox.Add(bmp_ctrl, 0, wx.ALIGN_CENTER | wx.TOP, 20)
            except Exception:
                pass
            
        info = (
            f"{get_text(lang_dict, 'developer', '开发者')}: {DEVELOPER}\n"
            f"{get_text(lang_dict, 'version', '版本')}: {VERSION}\n"
            f"{get_text(lang_dict, 'date', '日期')}: {DATE}\n"
            f"{get_text(lang_dict, 'core_version', '内核版本')}: {CORE_VERSION}"
        )
        
        label = wx.StaticText(panel, label=info)
        label.SetFont(wx.Font(12, wx.FONTFAMILY_DEFAULT, wx.FONTSTYLE_NORMAL, wx.FONTWEIGHT_NORMAL))
        vbox.Add(label, 0, wx.ALIGN_CENTER | wx.TOP, 20)
        
        panel.SetSizer(vbox)


class MainFrame(wx.Frame):
    """Chem2Line 主窗口"""
    def __init__(self, parent):
        super().__init__(parent, title=APP_NAME, size=(800, 600))
        
        self.config = load_config()
        language = self.config.get("language", "zh_cn")
        self.lang = load_language(language)
        self.database_path = self.config.get("default_database", get_res_path("lib", "db", "default_database.xml"))
        if not os.path.isabs(self.database_path) and not os.path.exists(self.database_path):
            # 兼容旧版本的相对路径配置
            filename = os.path.basename(self.database_path)
            fallback = get_res_path("lib", "db", filename)
            if os.path.exists(fallback):
                self.database_path = fallback
            else:
                self.database_path = get_res_path("lib", "db", "default_database.xml")

        self.smiles_dict = load_smiles_database(self.database_path)
        self.history = load_history()

        icon_path = get_res_path("lib", "media", "nctl.ico")
        if os.path.exists(icon_path):
            self.SetIcon(wx.Icon(icon_path, wx.BITMAP_TYPE_ICO))

        if "--debug" in sys.argv:
            enable_debug_mode(self, globals())

        self.output_type = "bondline"
        self.model3d_var = self.config.get("default_3d_model", "ball_and_stick")
        self.show_bond_angles_var = False
        self.show_surface_var = False
        self.pubchem_online_enabled = False

        self._build_menu()
        self._build_main_ui()
        self._update_history_menu()
        self.Center()

    def _t(self, key: str, default: str = "") -> str:
        return get_text(self.lang, key, default)

    def _add_history(self, smiles: str):
        if not self.config.get("record_history", True):
            return
        input_text = self.formula_entry.GetValue().strip()
        self.history = _add_to_history(smiles, input_text, self.history)
        self._update_history_menu()

    def _build_menu(self):
        menubar = wx.MenuBar()
        
        # File Menu
        file_menu = wx.Menu()
        save_menu = wx.Menu()
        item_save_png = save_menu.Append(wx.ID_ANY, self._t("save_as_png", "保存为PNG"))
        item_save_svg = save_menu.Append(wx.ID_ANY, self._t("save_as_svg", "保存为SVG"))
        file_menu.AppendSubMenu(save_menu, self._t("save_image", "保存图像"))
        item_config = file_menu.Append(wx.ID_ANY, self._t("config_title", "配置"))
        file_menu.AppendSeparator()
        item_history = file_menu.Append(wx.ID_ANY, self._t("view_long_history", "历史记录"))
        item_exit = file_menu.Append(wx.ID_EXIT, self._t("exit", "退出"))
        menubar.Append(file_menu, self._t("file", "文件"))

        self.Bind(wx.EVT_MENU, self._save_as_png, item_save_png)
        self.Bind(wx.EVT_MENU, self._save_as_svg, item_save_svg)
        self.Bind(wx.EVT_MENU, self._show_config, item_config)
        self.Bind(wx.EVT_MENU, self._show_long_history, item_history)
        self.Bind(wx.EVT_MENU, lambda e: self.Close(), item_exit)

        # Output Menu
        output_menu = wx.Menu()
        self.item_out_bondline = output_menu.AppendRadioItem(wx.ID_ANY, self._t("bondline_output", "键线式输出"))
        menubar.Append(output_menu, self._t("output", "输出"))
        self.Bind(wx.EVT_MENU, self._on_output_bondline, self.item_out_bondline)

        # Database Menu
        db_menu = wx.Menu()
        item_change_db = db_menu.Append(wx.ID_ANY, self._t("change_database", "更换数据库"))
        item_db_info = db_menu.Append(wx.ID_ANY, self._t("database_info", "关于数据库"))
        common_db_menu = wx.Menu()
        db_dir = get_res_path("lib", "db")
        if os.path.exists(db_dir):
            for db_file in os.listdir(db_dir):
                if db_file.endswith(".xml"):
                    item = common_db_menu.Append(wx.ID_ANY, db_file)
                    self.Bind(wx.EVT_MENU, lambda e, f=db_file: self._load_database(os.path.join(db_dir, f)), item)
        db_menu.AppendSubMenu(common_db_menu, self._t("common_databases", "常用数据库"))
        db_menu.AppendSeparator()
        self.item_pubchem_online = db_menu.AppendCheckItem(
            wx.ID_ANY,
            self._t("enable_pubchem_online", "启用 PubChem 联网查询"),
            self._t("enable_pubchem_online_help", "本地数据库无结果时访问 PubChem"),
        )
        self.item_pubchem_online.Check(self.pubchem_online_enabled)
        menubar.Append(db_menu, self._t("database", "数据库"))
        self.Bind(wx.EVT_MENU, self._change_database, item_change_db)
        self.Bind(wx.EVT_MENU, self._show_database_info, item_db_info)
        self.Bind(
            wx.EVT_MENU,
            self._on_pubchem_online_toggled,
            self.item_pubchem_online,
        )

        # 3D Model Menu
        model_menu = wx.Menu()
        self.item_m3d_ball = model_menu.AppendRadioItem(wx.ID_ANY, self._t("ball_and_stick", "球棍模型"))
        self.item_m3d_space = model_menu.AppendRadioItem(wx.ID_ANY, self._t("space_filling", "比例模型"))
        if self.model3d_var == "space_filling":
            self.item_m3d_space.Check(True)
        else:
            self.item_m3d_ball.Check(True)
        model_menu.AppendSeparator()
        self.item_show_bond_angles = model_menu.AppendCheckItem(wx.ID_ANY, self._t("show_bond_angles", "显示键角弧度"))
        self.item_show_surface = model_menu.AppendCheckItem(wx.ID_ANY, self._t("show_surface", "显示几何构型 (多面体)"))
        menubar.Append(model_menu, self._t("model3d_menu", "3D模型"))

        self.Bind(wx.EVT_MENU, self._on_m3d_ball, self.item_m3d_ball)
        self.Bind(wx.EVT_MENU, self._on_m3d_space, self.item_m3d_space)
        self.Bind(wx.EVT_MENU, self._on_show_bond_angles, self.item_show_bond_angles)
        self.Bind(wx.EVT_MENU, self._on_show_surface, self.item_show_surface)

        # Overlay Menu
        overlay_menu = wx.Menu()
        self.item_overlay_none = overlay_menu.AppendRadioItem(wx.ID_ANY, self._t("no_overlay", "无"))
        self.item_overlay_force = overlay_menu.AppendRadioItem(wx.ID_ANY, self._t("force_field", "力场"))
        menubar.Append(overlay_menu, self._t("overlay", "叠加显示"))
        self.Bind(wx.EVT_MENU, self._on_overlay_none, self.item_overlay_none)
        self.Bind(wx.EVT_MENU, self._on_overlay_force_field, self.item_overlay_force)

        # History Menu
        self.history_menu = wx.Menu()
        menubar.Append(self.history_menu, self._t("history", "历史记录"))

        # About Menu
        about_menu = wx.Menu()
        item_developer = about_menu.Append(wx.ID_ANY, self._t("developer", "开发者"))
        item_repo = about_menu.Append(wx.ID_ANY, self._t("repository", "软件仓库"))
        menubar.Append(about_menu, self._t("about", "关于"))
        self.Bind(wx.EVT_MENU, self._show_about, item_developer)
        self.Bind(wx.EVT_MENU, self._show_repository, item_repo)

        self.SetMenuBar(menubar)

    def _build_main_ui(self):
        panel = wx.Panel(self)
        vbox = wx.BoxSizer(wx.VERTICAL)

        input_label = wx.StaticText(panel, label=self._t("input_label", "请输入化学式或 SMILES："))
        input_label.SetFont(wx.Font(14, wx.FONTFAMILY_DEFAULT, wx.FONTSTYLE_NORMAL, wx.FONTWEIGHT_NORMAL))
        vbox.Add(input_label, 0, wx.ALIGN_CENTER | wx.TOP | wx.BOTTOM, 10)

        self.formula_entry = wx.TextCtrl(panel, size=(300, -1))
        self.formula_entry.SetFont(wx.Font(14, wx.FONTFAMILY_DEFAULT, wx.FONTSTYLE_NORMAL, wx.FONTWEIGHT_NORMAL))
        vbox.Add(self.formula_entry, 0, wx.ALIGN_CENTER | wx.BOTTOM, 10)

        btn_sizer = wx.BoxSizer(wx.HORIZONTAL)
        
        self.submit_btn = wx.Button(panel, label=self._t("submit_button", "生成键线式"))
        self.submit_btn.SetFont(wx.Font(14, wx.FONTFAMILY_DEFAULT, wx.FONTSTYLE_NORMAL, wx.FONTWEIGHT_NORMAL))
        self.Bind(wx.EVT_BUTTON, self._on_submit, self.submit_btn)
        btn_sizer.Add(self.submit_btn, 0, wx.ALL, 5)

        self.view_3d_btn = wx.Button(panel, label=self._t("view_3d_button", "显示3D视图"))
        self.view_3d_btn.SetFont(wx.Font(14, wx.FONTFAMILY_DEFAULT, wx.FONTSTYLE_NORMAL, wx.FONTWEIGHT_NORMAL))
        self.view_3d_btn.Disable()
        self.Bind(wx.EVT_BUTTON, self._on_view_3d, self.view_3d_btn)
        btn_sizer.Add(self.view_3d_btn, 0, wx.ALL, 5)

        self.analyze_btn = wx.Button(panel, label=self._t("analyze_button", "分析分子"))
        self.analyze_btn.SetFont(wx.Font(14, wx.FONTFAMILY_DEFAULT, wx.FONTSTYLE_NORMAL, wx.FONTWEIGHT_NORMAL))
        self.analyze_btn.Disable()
        self.Bind(wx.EVT_BUTTON, self._on_analyze, self.analyze_btn)
        btn_sizer.Add(self.analyze_btn, 0, wx.ALL, 5)

        vbox.Add(btn_sizer, 0, wx.ALIGN_CENTER | wx.BOTTOM, 20)

        self.result_bitmap = wx.StaticBitmap(panel)
        vbox.Add(self.result_bitmap, 1, wx.ALIGN_CENTER | wx.ALL, 10)
        self.current_pil_image = None
        self.current_smiles = None

        panel.SetSizer(vbox)

    def _get_selected_smiles(self) -> str:
        input_text = self.formula_entry.GetValue().strip()
        if not input_text:
            wx.MessageBox(
                self._t("input_empty_message", "请输入化学式或 SMILES"),
                f"{APP_NAME} - {self._t('input_empty_title', '输入为空')}",
                wx.OK | wx.ICON_WARNING
            )
            return ""

        # 检查是否本身就是有效的 SMILES
        mol = Chem.MolFromSmiles(input_text)
        if mol is not None:
            return input_text

        # 本地数据库查询
        smiles_list = get_smiles_options(input_text, self.smiles_dict)
        
        # 本地数据库无结果时，仅在用户显式开启后访问 PubChem
        if not smiles_list and self.pubchem_online_enabled:
            wx.BeginBusyCursor()
            try:
                smiles_list = query_pubchem_smiles(input_text)
            finally:
                wx.EndBusyCursor()

        if not smiles_list:
            if self.pubchem_online_enabled:
                lookup_detail = self._t(
                    "local_and_pubchem_not_found",
                    "本地数据库和 PubChem 均无匹配结果",
                )
            else:
                lookup_detail = self._t(
                    "pubchem_online_disabled_hint",
                    "本地数据库无匹配结果；可在“数据库”菜单中启用 PubChem 联网查询",
                )
            raise ValueError(
                f"{self._t('error_not_found', '找不到')} '{input_text}' "
                f"{self._t('smiles_representation', '的 SMILES 表示')}\n"
                f"({lookup_detail})"
            )

        if len(smiles_list) == 1:
            return smiles_list[0]
        
        dlg = SmilesSelectionDialog(self, smiles_list, self.lang)
        res = dlg.ShowModal()
        selected = dlg.selected_smiles
        dlg.Destroy()
        if res == wx.ID_OK:
            return selected
        return ""

    def _on_submit(self, event):
        try:
            smiles = self._get_selected_smiles()
            if not smiles:
                return

            img = formula_to_bondline(smiles)
            self.current_pil_image = img
            bitmap = pil_to_wx(img)
            self.result_bitmap.SetBitmap(bitmap)
            self.result_bitmap.GetParent().Layout()

            self.current_smiles = smiles
            self.view_3d_btn.Enable()
            self.analyze_btn.Enable()
            self._add_history(smiles)

        except ValueError as e:
            wx.MessageBox(
                f"{self._t('error_code', '错误代码')}: 1001\n{e}",
                f"{APP_NAME} - {self._t('error_not_found_title', '未找到结果')}",
                wx.OK | wx.ICON_ERROR
            )
        except Exception as e:
            wx.MessageBox(
                f"{self._t('error_code', '错误代码')}: 1000\n{e}",
                f"{APP_NAME} - {self._t('error_unknown_title', '未知错误')}",
                wx.OK | wx.ICON_ERROR
            )

    def _on_analyze(self, event):
        try:
            smiles = getattr(self, "current_smiles", None)
            if not smiles:
                smiles = self._get_selected_smiles()
            if not smiles:
                return

            properties = analyze_molecule(smiles, self.lang)
            dlg = MoleculeAnalysisDialog(self, properties, self.lang)
            dlg.ShowModal()
            dlg.Destroy()
            self._add_history(smiles)

        except ValueError as e:
            wx.MessageBox(
                f"{self._t('error_code', '错误代码')}: 1001\n{e}",
                f"{APP_NAME} - {self._t('error_not_found_title', '未找到结果')}",
                wx.OK | wx.ICON_ERROR
            )
        except Exception as e:
            wx.MessageBox(
                f"{self._t('error_code', '错误代码')}: 1000\n{e}",
                f"{APP_NAME} - {self._t('error_unknown_title', '未知错误')}",
                wx.OK | wx.ICON_ERROR
            )

    def _on_overlay_force_field_action(self):
        try:
            smiles = self._get_selected_smiles()
            if not smiles:
                return

            img = overlay_force_field(smiles)
            self.current_pil_image = img
            bitmap = pil_to_wx(img)
            self.result_bitmap.SetBitmap(bitmap)
            self.result_bitmap.GetParent().Layout()

        except ValueError as e:
            wx.MessageBox(
                f"{self._t('error_code', '错误代码')}: 1001\n{e}",
                f"{APP_NAME} - {self._t('error_not_found_title', '未找到结果')}",
                wx.OK | wx.ICON_ERROR
            )
        except RuntimeError as e:
            wx.MessageBox(
                f"{self._t('error_code', '错误代码')}: 1002\n{e}",
                f"{APP_NAME} - {self._t('error_generation_failed_title', '生成失败')}",
                wx.OK | wx.ICON_ERROR
            )
        except Exception as e:
            wx.MessageBox(
                f"{self._t('error_code', '错误代码')}: 1000\n{e}",
                f"{APP_NAME} - {self._t('error_unknown_title', '未知错误')}",
                wx.OK | wx.ICON_ERROR
            )

    def _save_as_png(self, event):
        if not self.current_pil_image:
            return
        dlg = wx.FileDialog(
            self, message=self._t("save_as_png", "保存为PNG"),
            wildcard="PNG files (*.png)|*.png",
            style=wx.FD_SAVE | wx.FD_OVERWRITE_PROMPT
        )
        if dlg.ShowModal() == wx.ID_OK:
            file_path = dlg.GetPath()
            self.current_pil_image.save(file_path)
            wx.MessageBox(
                f"{self._t('save_success_message', '图像已保存到')} {file_path}",
                f"{APP_NAME} - {self._t('save_success_title', '保存成功')}",
                wx.OK | wx.ICON_INFORMATION
            )
        dlg.Destroy()

    def _save_as_svg(self, event):
        try:
            smiles = getattr(self, "current_smiles", None)
            if not smiles:
                return

            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                raise ValueError(f"无效的 SMILES: {smiles}")

            dlg = wx.FileDialog(
                self, message=self._t("save_as_svg", "保存为SVG"),
                wildcard="SVG files (*.svg)|*.svg",
                style=wx.FD_SAVE | wx.FD_OVERWRITE_PROMPT
            )
            if dlg.ShowModal() == wx.ID_OK:
                file_path = dlg.GetPath()
                Draw.MolToFile(mol, file_path, imageType="svg")
                wx.MessageBox(
                    f"{self._t('save_success_message', '图像已保存到')} {file_path}",
                    f"{APP_NAME} - {self._t('save_success_title', '保存成功')}",
                    wx.OK | wx.ICON_INFORMATION
                )
            dlg.Destroy()
        except (ValueError, RuntimeError) as e:
            wx.MessageBox(str(e), f"{APP_NAME} - Error", wx.OK | wx.ICON_ERROR)

    def _change_database(self, event):
        dlg = wx.FileDialog(
            self, message=self._t("change_database", "更换数据库"),
            wildcard="XML files (*.xml)|*.xml",
            style=wx.FD_OPEN | wx.FD_FILE_MUST_EXIST
        )
        if dlg.ShowModal() == wx.ID_OK:
            self._load_database(dlg.GetPath())
        dlg.Destroy()

    def _load_database(self, file_path: str):
        dlg = LoadingDialog(
            self,
            f"{APP_NAME} - {self._t('loading_database_title', '加载数据库中')}",
            self._t("loading_database_message", "加载中，请稍候...")
        )
        
        def _do_load():
            try:
                new_dict = load_smiles_database(file_path)
                info = get_database_info(file_path)
                info_str = "\n".join(f"{k}: {v}" for k, v in info.items())
                
                def _success():
                    self.smiles_dict = new_dict
                    self.database_path = file_path
                    dlg.CloseDialog()
                    wx.MessageBox(
                        f"{self._t('current_database_info', '当前数据库信息')}:\n{info_str}",
                        f"{APP_NAME} - {self._t('database_changed_title', '数据库已更换')}",
                        wx.OK | wx.ICON_INFORMATION
                    )
                wx.CallAfter(_success)
            except Exception as e:
                def _fail():
                    dlg.CloseDialog()
                    wx.MessageBox(
                        f"{self._t('error_loading_database', '无法加载数据库')}: {e}",
                        f"{APP_NAME} - {self._t('error_unknown_title', '错误')}",
                        wx.OK | wx.ICON_ERROR
                    )
                wx.CallAfter(_fail)

        threading.Thread(target=_do_load, daemon=True).start()
        dlg.ShowModal()
        dlg.Destroy()

    def _show_database_info(self, event):
        info = get_database_info(self.database_path)
        info_str = "\n".join(f"{self._t(k, k)}: {v}" for k, v in info.items())
        wx.MessageBox(
            info_str,
            f"{APP_NAME} - {self._t('database_info', '数据库信息')}",
            wx.OK | wx.ICON_INFORMATION
        )

    def _update_history_menu(self):
        for item in self.history_menu.GetMenuItems():
            self.history_menu.Delete(item.GetId())

        for entry in self.history[-5:]:
            item = self.history_menu.Append(wx.ID_ANY, entry["smiles"])
            self.Bind(wx.EVT_MENU, lambda e, s=entry["smiles"]: self.formula_entry.SetValue(s), item)

    def _show_long_history(self, event):
        dlg = HistoryDialog(self, self.history, self.lang)
        dlg.ShowModal()
        dlg.Destroy()

    def _on_view_3d(self, event):
        smiles = getattr(self, "current_smiles", None)
        if not smiles:
            return
        viewer = MoleculeViewer(
            self, smiles, 
            model_type=self.model3d_var, 
            lang_dict=self.lang,
            show_bond_angles=self.show_bond_angles_var,
            show_surface=self.show_surface_var
        )
        viewer.Show()

    def _show_config(self, event):
        dlg = ConfigDialog(self, self.config, self.lang)
        dlg.ShowModal()
        dlg.Destroy()

    def _show_about(self, event):
        dlg = AboutDialog(self, self.lang)
        dlg.ShowModal()
        dlg.Destroy()

    def _show_repository(self, event):
        wx.MessageBox(
            f"GitHub: {REPOSITORY}",
            f"{APP_NAME} - {self._t('repository_title', '软件仓库')}",
            wx.OK | wx.ICON_INFORMATION
        )

    def _on_output_bondline(self, event):
        self.output_type = "bondline"

    def _on_overlay_none(self, event):
        self.output_type = "none"

    def _on_overlay_force_field(self, event):
        self.output_type = "force_field"
        self._on_overlay_force_field_action()

    def _on_pubchem_online_toggled(self, event):
        """仅在用户显式勾选后允许本次会话访问 PubChem。"""
        self.pubchem_online_enabled = self.item_pubchem_online.IsChecked()

    def _on_m3d_ball(self, event):
        self.model3d_var = "ball_and_stick"

    def _on_m3d_space(self, event):
        self.model3d_var = "space_filling"

    def _on_show_bond_angles(self, event):
        self.show_bond_angles_var = self.item_show_bond_angles.IsChecked()

    def _on_show_surface(self, event):
        self.show_surface_var = self.item_show_surface.IsChecked()


class Chem2LineApp(wx.App):
    """Chem2Line 主应用程序类"""
    def OnInit(self):
        self.frame = MainFrame(None)
        self.frame.Show()
        return True


def main():
    def handle_exception(exc_type, exc_value, exc_traceback):
        traceback.print_exception(exc_type, exc_value, exc_traceback)
        tb_str = "".join(traceback.format_exception(exc_type, exc_value, exc_traceback))
        
        def show_dialog():
            app = wx.GetApp()
            parent = app.GetTopWindow() if app else None
            dlg = ExceptionDialog(
                parent, 
                title="未处理的异常 (Unhandled Exception)", 
                msg="Chem2Line 遇到了一个错误。如果您认为这是 Bug，请复制以下信息反馈给开发者：", 
                traceback_str=tb_str
            )
            dlg.ShowModal()
            dlg.Destroy()
            
        if wx.GetApp():
            wx.CallAfter(show_dialog)

    sys.excepthook = handle_exception
    # Python 3.8+ 支持捕获子线程中的未处理异常
    if hasattr(threading, 'excepthook'):
        threading.excepthook = lambda args: handle_exception(args.exc_type, args.exc_value, args.exc_traceback)

    app = Chem2LineApp()
    app.MainLoop()

if __name__ == "__main__":
    main()
