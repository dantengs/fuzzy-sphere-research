# 有限球 2.1.0 图表与三页报告核对

完整数据包 (`final1.json`)和中文报告 (`brief1.json`)是固定受限空间的确定性计算档案。首次查阅前和提交凭据后都通过独立脚本检查。报告保留原先的主行、失败标记和未测点。单独列出的 N = 8 显式对照未使用已知本征矢制备试探态。严禁把受限空间的第八层主行直接称为收敛谱、蒙卡结果或连续极限。

核对了三页渲染、两张表的 180 个单元和四幅面板的源坐标。散点存在重合，约束每条曲线到记录位置的检查和对像素的独立识别有不同的能力。13 处为同像素，PNG 仍有 3 处、PDF 仍有 2 处不能逐点确认。个别残差平方为负时按约定留空。读数应使用表格。此复核不会补出缺失值。

~~~text
python -I -B -S experiments/so3_deep/study/verify_final.py final1
PASS files=25 combined=10 explicit=6 depths=240 cli=72 panels=4 series=16 signals=10 retention=1680
python -I -B experiments/so3_deep/study/verify_render.py
PASS panels=4 series=16 PNG clear=88 partial=22 hidden=0 unresolved=3 same_pixel=13 PDF clear=88 partial=23 hidden=0 unresolved=2 same_pixel=13
python -I -B experiments/so3_deep/study/verify_brief.py brief1
PASS pages=3 tables=2 cells=180 committed=1
receipt and archive SHA-256
7cff7822c284e6546bf139c917dc77870c8d9811c60aaf8d24750ba9e8678154 901fec9180a68d883e959de2ebbc86317d78e08eafba5e004fd431e2da4eddc0
c0f7b9ded892e0211b7164c9969d61838f9d3d2d178fb9f6cba60d44c23b90ae 23b0f0ab44301bc929c5e1090b5a4c5b46dc314292349799db65b67daca47e8b
~~~
