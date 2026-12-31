# 延迟线 PPAC 讲义的维护

公开仓库提供完整的 [HTML 讲义](../Delay_Line_PPAC_time_domain.html)。重建时使用本地课程目录中保存的 `chapter4/PPAC/Delay_Line_PPAC.ipynb`，该文件仅供本地编辑和计算。

用 Python 3、NumPy 2.0 以上版本、Matplotlib 3.7 以上版本、IPython 和 matplotlib-inline 运行。图和表使用已保存的输出。更改计算条件后，从头运行并更新文中的默认条件与数值。

离线阅读页由已执行的 notebook 生成。导出使用 Python 的 nbformat、nbconvert、Beautiful Soup、Pygments，以及 Node.js 和 KaTeX。安装标准的 katex 包，或将 KATEX_DIST 指向本地 KaTeX 的 dist 目录。在课程根目录运行以下命令。

    python chapter4/PPAC/_build/reader.py

输出为 chapter4/PPAC/Delay_Line_PPAC_time_domain.html。导出时嵌入公式、字体和插图，代码及复算明细默认折叠。fold_diagnostics 控制是否把数值明细与代码放在一起，show_measurement_table 保留正文需要的测量表。发布后复查课程资料入口和第 9 节的图表。网页提供讲义与可展开的代码。
