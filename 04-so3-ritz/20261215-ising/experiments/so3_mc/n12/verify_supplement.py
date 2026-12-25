def verify_supplement(folder, data, origin):
    import csv
    import math
    from pathlib import Path
    from html.parser import HTMLParser

    def require(condition):
        if not condition:
            raise ValueError("SUPPLEMENT_MISMATCH")

    def number(x):
        if x is None:
            return "—"
        require(math.isfinite(x))
        return format(x, ".5g") if x else "0"

    def measurement(x):
        if x is None:
            return "—"
        return number(x["value"]) + " ± " + number(x["se"])

    def joined(values, separator="、"):
        return separator.join(map(str, values)) or "无"

    translations = {
        "INFLUENCE": "个别群影响大",
        "BIAS": "删群偏差超限",
        "NO_MASS": "权重为零",
        "CONCENTRATION": "贡献集中",
        "SIGN_OR_SNR": "符号或信噪比不足",
        "INSERTION_IDENTITY": "插入恒等式不一致",
        "RANK_LOSS": "秩不足",
        "NONPOSITIVE_METRIC_DIAGONAL": "度量对角元非正",
        "NEGATIVE_RESIDUAL2": "残差平方估计为负",
        "SAMPLED_CONCENTRATION": "抽样权重集中",
        "NO_SAMPLED_MASS": "抽样未见贡献",
        "SAMPLED_MASS_LOST_ON_DELETION": "删群后抽样贡献消失",
        "IDENTICAL_SIGNED_DELETIONS": "带符号矩删群无变化",
        "NO_EMPIRICAL_DELETE_SPREAD": "删群未测出波动",
    }

    def reasons(flags):
        return joined(sorted({
            translations[f.rsplit("/", 1)[-1]] for f in flags
        }))

    class Tables(HTMLParser):
        def __init__(self):
            super().__init__(convert_charrefs=True)
            self.depth = 0
            self.sections = 0
            self.tables = []
            self.current = None
            self.row = None
            self.cell = None
            self.heading = None
            self.title = None

        def handle_starttag(self, tag, attrs):
            attrs = dict(attrs)
            if tag == "section":
                if self.depth:
                    self.depth += 1
                elif "supp" in attrs.get("class", "").split():
                    self.sections += 1
                    self.depth = 1
                return
            if not self.depth:
                return
            if tag == "h3":
                self.heading = []
            elif tag == "table":
                require(self.current is None and self.title is not None)
                self.current = []
            elif tag == "tr":
                require(self.current is not None and self.row is None)
                self.row = []
            elif tag in ("th", "td"):
                require(self.row is not None and self.cell is None)
                self.cell = []

        def handle_data(self, value):
            if self.cell is not None:
                self.cell.append(value)
            elif self.heading is not None:
                self.heading.append(value)

        def handle_endtag(self, tag):
            if not self.depth:
                return
            if tag == "section":
                self.depth -= 1
            elif tag == "h3":
                require(self.heading is not None)
                self.title = "".join(self.heading)
                self.heading = None
            elif tag in ("th", "td"):
                require(self.cell is not None)
                self.row.append("".join(self.cell))
                self.cell = None
            elif tag == "tr":
                require(self.row is not None and self.cell is None)
                self.current.append(self.row)
                self.row = None
            elif tag == "table":
                require(self.current is not None and self.row is None)
                self.tables.append((self.title, self.current))
                self.current = None
                self.title = None

    def check_csv(filename, header, rows):
        expected = [["origin"] + header.split()]
        expected.extend([
            [origin] + ["" if x is None else str(x) for x in row]
            for row in rows
        ])
        with (folder / filename).open(
            encoding="utf-8-sig", newline=""
        ) as stream:
            require(list(csv.reader(stream, strict=True)) == expected)

    try:
        folder = Path(folder)
        require(origin in ("SYNTHETIC_NO_PHYSICS", "N12_G1_PILOT"))
        require({"af", "direct"} <= set(data))
        if "synthetic" in data:
            require(data["synthetic"] is
                    (origin == "SYNTHETIC_NO_PHYSICS"))

        jobs = (("dmain", "A"), ("drep", "B"))
        sectors = (
            "vac2", "J2", "phi2", "T1", "vac1", "J1", "phi1"
        )
        channels = {
            "vac": "真空能量", "J": "J", "phi": "φ", "T": "T"
        }
        moments = [
            c + "/" + ij
            for c in ("vac", "J", "phi", "T")
            for ij in (
                ("00", "01", "11") if c == "T"
                else ("11", "12", "22")
            )
        ]
        layers = (("1", "一"), ("2", "二"), ("all", "合计"))
        states = {
            "OBSERVED": "有贡献",
            "STRUCTURAL_ZERO": "结构性零",
            "NO_OBSERVED_MASS": "抽样未见贡献",
        }
        fields = (
            "effective_groups", "max_group_share",
            "max_draw_share", "sign"
        )
        diagnostics = data["direct"]["diagnostics"]
        require(set(diagnostics) == {"dmain", "drep"})

        ranks, roots, constants, screens = [], [], [], []
        csv_roots, csv_screens = [], []

        for job, run in jobs:
            d = diagnostics[job]
            require(set(d["tables"]) == set(sectors))
            require(set(d["roots"]) == set(sectors))
            require(set(d["sampled_portion"]) == set(moments))

            for key in sectors:
                t = d["tables"][key]
                depth = int(key[-1])
                require(t["depth"] == depth)
                label = channels[key[:-1]] + " · " + key[-1] + " 列"
                ranks.append([
                    run, label, str(depth), str(t["full_rank"]),
                    str(t["minimum_rank"]),
                    joined(t["missing_groups"], ", "),
                    joined(t["invalid_groups"], ", "),
                    reasons(t["flags"])
                ])

                entries = d["roots"][key]
                require(len(entries) == (depth if t["available"] else 0))
                for index, entry in enumerate(entries):
                    require(entry["index"] == index)
                    sq = entry["residual2"]
                    norm = entry["residual"]
                    neg = entry["negative_full"]
                    groups = entry["negative_groups"]
                    minimum = entry["minimum_deleted_residual2"]
                    require(neg is (sq["value"] < 0))
                    require(bool(groups) == (minimum < 0))
                    require((norm is None) == (neg or bool(groups)))

                    roots.append([
                        run, label, str(index + 1), measurement(sq),
                        "是" if neg else "否", joined(groups, ", "),
                        number(minimum), measurement(norm)
                    ])
                    csv_roots.append([
                        job, key, t["full_rank"], t["minimum_rank"],
                        index, sq["value"], sq["se"], neg,
                        "|".join(map(str, groups)), minimum,
                        entry["minimum_deleted_residual2_group"],
                        None if norm is None else norm["value"],
                        None if norm is None else norm["se"],
                        "|".join(entry["flags"])
                    ])

            constants.append([
                run, joined(d["constant_signed_deletions"]),
                joined(d["constant_sign_deletions"]),
                joined(d["supplemental_flags"])
            ])

            for moment in moments:
                portions = d["sampled_portion"][moment]
                require(set(portions) == {"1", "2", "all"})
                for tag, description in layers:
                    item = portions[tag]
                    status = item["status"]
                    values = [item.get(field) for field in fields]
                    require(status in states)
                    if status == "OBSERVED":
                        require(all(x is not None for x in values))
                    else:
                        require(all(x is None for x in values))

                    screens.append([
                        run, moment, description, states[status],
                        *map(number, values), reasons(item["flags"])
                    ])
                    csv_screens.append([
                        job, moment, tag, status, *values,
                        "|".join(item["flags"])
                    ])

        require(len(ranks) == 14 and len(screens) == 72)
        check_csv(
            "screens.csv",
            "job moment stratum status effective_groups "
            "max_group_share max_draw_share sign flags",
            csv_screens
        )
        check_csv(
            "residuals.csv",
            "job sector full_rank minimum_rank root_index "
            "residual2 se2 negative_full negative_groups "
            "min_delete_residual2 min_group norm norm_se flags",
            csv_roots
        )

        expected = [
            ("重叠矩阵的秩", [[
                "运行", "子空间", "列数", "秩", "最小秩",
                "缺秩组", "对角异常组", "标记"
            ]] + ranks),
            ("所有可用根的残差", [[
                "运行", "子空间", "根", "残差平方 ± 标准误",
                "全样本负", "负值组", "删群最小值", "残差 ± 标准误"
            ]] + roots),
            ("删群与权重检查", [[
                "运行", "带符号矩删群无变化",
                "符号比删群无变化", "额外标记原文"
            ]] + constants),
            ("剔除确定性部分的抽样诊断", [[
                "运行", "通道 / 矩", "层", "支撑情况",
                "有效群数", "最大群份额", "单次最大份额",
                "符号比", "标记"
            ]] + screens),
        ]

        page = (folder / "index.html").read_text(encoding="utf-8")
        marker = (
            "合成排版测试 · 无物理数据"
            if origin == "SYNTHETIC_NO_PHYSICS"
            else "小统计量试算 · 仅供判断信号"
        )
        require(marker in page)
        parser = Tables()
        parser.feed(page)
        parser.close()
        require(parser.sections == 1 and parser.depth == 0)
        require(parser.current is None and parser.cell is None)
        require(parser.tables == expected)
        return True

    except Exception:
        raise ValueError("SUPPLEMENT_VERIFICATION_FAILED") from None
