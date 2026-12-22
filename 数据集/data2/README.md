# data2：河流流量与流速场数据

仅保留 3 个 CSV。来源为 NEON、ARIK（Arikaree River）同一测站的 DP1.20048.001 / RELEASE-2026。数据期为 2014-07-01 至 2024-09-03。

| 文件 | 行数 | 一行代表什么 | 主要用途 |
|---|---:|---|---|
| surveys.csv | 187 | 一次现场记录（含未成功测量记录） | 水位—流量拟合、测次质量与关联 |
| cross_section_points.csv | 4171 | 一个人工断面测点 | 一维插值、断面面积与流量 |
| adcp_cells.csv | 23581 | 一个 ADCP 航次内某时刻的水层单元 | 二维流速重构、积分、布点实验 |

## 如何使用
三个表通过 `survey_id` 关联。请勿按日期或 event_id 直接合并：原始数据有同一天同一 event_id 的不同记录，清洗时保留了各自身份。人工测点优先通过原始 recorduid 关联；该字段缺失时，仅在 event_id 唯一时回退关联。全部行均已验证能关联到 surveys。

### surveys.csv
- survey_id：整理后的测次编号；source_uid：原始唯一编号；event_id：原始事件编号。
- datetime_utc：UTC 测量时间；measurement_location：断面位置标识；gauge_id：水位尺标识；method：测量方法。
- stage_m：水位尺读数（m），不是河道平均水深；discharge_m3s：流量（m³/s），已由官方 L/s 除以 1000。
- has_stage_discharge：水位和流量均非空为 1，共 182 行；仅代表字段齐全，不代表质量合格。
- reported_uncertainty95_pct：官方汇总表中的 95% 不确定性百分数。
- qrev_uncertainty95_pct：原始 QRev MAT 的 uncertainty.total95，单独保留，不冒充官方汇总表值。
- qrev_quality_issues：QRev 中 caution/warning 项；sampling_issue、stage_status、low_velocity_flag、data_quality_flag、remarks 保留原始问题与备注。

### cross_section_points.csv
- point_id：原始测点唯一编号；station_number：测点序号；distance_m：沿测量带的距离；depth_m：水深。
- mean_velocity_mps：官方平均流速（m/s）。
- velocity_20pct_from_bed_mps、velocity_60pct_from_bed_mps、velocity_80pct_from_bed_mps：官方字段定义为从河床起相应水深比例处流速，不是从水面起；使用时注意仪器协议与此定义。
- profile_method：原始测速方式。1 point 只保留 60% 字段；2 point 只保留 20%、80% 字段；0 point/岸边记录的分层测速字段留空。未使用字段里的占位零已清空，真实平均流速为零的记录不删除。
- basic_valid：距离和平均流速非空且水深非负为 1，只是基础检查。
- low_velocity_flag、data_quality_flag：保留原始质量信息。缺失质量标记不等同于质量合格。

### adcp_cells.csv
- 含 3 次测量、21 个航次，以 transect_id 区分。ensemble 为时间采样序号，cell 为垂向单元序号（均从 1 起）。
- cell_depth_m、cell_size_m、water_depth_m：QRev 单元深度、单元厚度和处理后的水深。
- east_velocity_mps、north_velocity_mps：QRev u_mps/v_mps；east_velocity_processed_mps、north_velocity_processed_mps：QRev 处理后的分量。保留两套值以区别处理影响，不将它们当作两套独立观测。
- boat_east_velocity_mps、boat_north_velocity_mps：所选导航参考下处理后的船速分量。
- ensemble_duration_s、elapsed_end_s：采样时段长度、按原始完整时间轴累加的结束时刻；同一 ensemble 的所有水层共享船速和时段长度。
- passes_all_qrev_filters：原始 validData 各过滤层全部通过为 1（14011 行）；above_sidelobe_limit：位于旁瓣干扰界限以上为 1。这些是单元标记，不能替代测次质量评价。
- selected_transect：是否被 QRev 选用；coordinate_system、navigation_reference：坐标系和导航参考；source_file：原始 PD0 文件名。
- start_bank：航次起始岸；left_bank_gap_m、right_bank_gap_m：未测岸边段的距离，用于后续岸边补偿。
- 已排除断面采样范围外、深度非有限、位于水体外及原始/处理流速均无有限东向分量的单元；保留剩余单元的质量标志和空值，未补造盲区、岸边或缺测流速。
- 本表没有直接给出固定断面的横坐标：ensemble 不是等距测点，不能当距离使用。后续应结合船速、时段长度、航向与岸边距离恢复轨迹并投影，使用穿过断面的法向流速积分，不能直接积分水平速度大小。

## 清洗规则与研究限制
- UTF-8 BOM 编码，便于 Excel 打开；列名含单位；缺失值使用空白；不输出 DataFrame 索引。
- 删除无关人员信息与重复站点字段；保留原始来源编号；按测次、测点距离或航次采样顺序排序。
- 不将低流速、零流量、异常或干涸记录悄悄删除，不通过插值把原始数据变成看似完整的观测。
- 三次 ADCP 的 QRev 95% 相对不确定性约为 92.50%、27.83%、89.83%，均有测次级质量提示。它们可用于探索和方法实验，但不可当作高精度真值；正式研究必须据此讨论限制。
- 跨多年水位—流量拟合仍需检查水位尺基准及河床变化；有相同位置标识不意味着河床多年不变。

原始文件保存在 ../../数据/题目9_NEON，未修改。清洗脚本为 ../../代码/prepare_data2.py，可在项目根目录运行 python 代码/prepare_data2.py 重建三个 CSV。

来源：https://data.neonscience.org/data-products/DP1.20048.001
引用 DOI：https://doi.org/10.48443/qxb5-9d50
