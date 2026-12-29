---
name: steadymix
description: 在 Woo-kk/SteadyMix 的 steadymix-v1 分支实际运行人民币组合 CLI。适用于 Dot 或 Codex 查询资产配置、宏观与风险、再平衡、定投、新增资金、持仓对账、记账、个人收益和永久组合回测。仅供人工复核，不下单。
---

# SteadyMix 操作指引

## 先确定运行环境

- 工作目录应有 `sm`、`steadymix/policy.toml`、`docs/steadymix/guide.md`。新任务检出 `Woo-kk/SteadyMix` 的 `steadymix-v1` 分支或用户指定的已审查版本。不要切换有未保存改动的工作树，不在陌生代码、外部 PR 或公共 CI 环境传入私人凭证。
- 在仓库根目录运行 `umask 077`。首次使用，或缺少本地 Riskfolio 扩展时运行 `./scripts/setup-steadymix`。有独立安装需要时，查看使用手册。
- **Dot 定期任务与跨会话个人查询**先执行 `export STEADYMIX_REQUIRE_SHARED=1`，再执行 `./sm doctor`。要求返回 `ok=true`、`storage=postgresql`、`data.repository_build=true`。凭证仅从用户已绑定的私有环境变量 `STEADYMIX_DATABASE_URL` 传入。缺少连接或连接失败时说明无法读取共享账本，停止给出个人操作建议。不要取消此保护后假装读到了个人账户。
- 用户明确使用单机账本，或仅研究市场和策略时可用默认 SQLite。若共享连接缺失，只能在隔离的空白目录做用户要求的公开市场分析，标明未读到账本。不要自行切库、创建外部服务或复制私人信息。
- 切勿打印凭证、完整环境、原始交易清单或个人文件路径。私人账户输出只在授权的私人会话提供所需摘要。不要将文件、输出、日志、密钥或截图放入仓库、工单或公开平台。

## 用一次刷新回答一组问题

1. 每批联网调用一次 `./sm analyze --compare`。这会刷新数据、读取账本并保存报告。也可先 `./sm update`，再 `./sm analyze --offline --compare`。不要高频抓取。
2. 默认标准输出为一份 JSON。检查进程退出码、`ok`、`schema_version=1`、`storage`，再读 `data`。错误时只报告可安全复述的错误，不猜测缺失数据。网络失败后如需解释旧报告，可用 `./sm history` 与 `./sm history --id <报告ID>`，明确标注历史日期，不沿用旧指令。
3. 同批后续命令用 `--snapshot <data.provenance.snapshot>` 固定行情。若 `provenance.ledger_revision` 改变，需按新账本重新核算。用 `--no-save` 做一次性试算。历史 `--as-of YYYY-MM-DD` 只作复盘。
4. 问「新增一万元」时运行 `./sm analyze --snapshot <快照ID> --contribution 10000`。情景仅用新增资金买入，不卖出、不入账。已录入的入金不能再作为新增资金叠加。用户要求对已到账的存款或分红做再投资试算时，改用 `--deploy-cash 金额`，核对 `deploy_cash_unused`。只有用户明确要求临时复核时才用 `--review-now`。用户要求的现金底线可用 `--cash-floor` 试算。
5. 个人盈亏看 `./sm performance --snapshot <快照ID>`。区分净投入、累计盈亏、时间加权收益、CAGR、当前和最大回撤、XIRR 与待确认分红。空值表示不可估算。历史策略研究用 `./sm backtest --snapshot <快照ID>` 或 `./sm study --snapshot <快照ID>`，区分开发期、选择期和 2024 年起保留期。回测数据不能充当个人收益。
6. 对账用 `./sm reconcile --snapshot <快照ID> --no-save`，将用户授权的收盘对账单 JSON 通过标准输入传入。若 `matched=false`，先报告差异、冻结资金和在途款项风险，等待核实后再给出操作建议。

## 解释规则

- 报告市场收盘日 `as_of`、北京时间、币种、账本状态和最后一条有效流水日期。用 `actual` 表示原账户，用 `plan.before` 表示加入模拟资金后，用 `plan.projected` 表示估算交易后。若 `account_status=empty`，明确无法评价个人持仓。只展示模型或用户明确要求的空仓试算。
- 用 `strategy.weights`、`plan.target_amounts`、`plan.product_targets` 和 `plan.drift` 解释目标与偏离。宏观指标注明各自 `period` 和 `usable_from`。只有 `macro.used_for_weights=true` 才称宏观指标实际参与调权。不要根据新闻或直觉替换算法输出。
- 以 `plan.action` 为准。`hold` 表示保持或按原因等待，`unfunded` 表示无可配置资金，`blocked` 表示不能给出交易清单。只有 `review_orders` 对应待人工复核的计划。若 `unmet_cash_floor>0`，优先说明现金缺口和可核实的货基赎回金额。严禁将待收款视为可用余额。
- 对场内 ETF 的 `orders` 报告方向、代码、份额、估算成交额、佣金和现金净变化。成本已包含佣金与滑点，避免重复扣费。说明 `blocked` 的具体原因、新资金余额与保留现金。需要卖出时先核对实际到账，再重算买入。下单前由用户核实实时报价、申赎、限额、折溢价和交易规则，系统不连接券商。
- 目标资产未买到时，指出实际缺口和 `instruments[代码].one_lot_cash_estimate`。不要自动替换产品。用户明确要求比较小额方案时，可另行试算 `--profile retail`。这会用有政策性银行信用、利差和流动性风险的 003376 作为债券工具。结果属于独立方案，不能直接套用主研究的选型结论。
- 对 `venue=open_end` 的申购，只按 `subscription_total` 报告含费申请总额，份额为估计值。赎回按 `shares` 申请，`redemption_receivable` 为预计待到账净款。交易前核实收款平台、限额、费率、预约及截止时间。禁止用同日场内卖出回款支撑场外申购，禁止把未确认申请和在途款重复使用。
- 风险以 `risk.actual`、`risk.target` 和有交易时的 `risk.projected` 分开报告，点出集中度、波动、尾损、历史压力、现金及跨境限制。不要把压力回放当作损失上限。逐条检查 `warnings`、`macro.missing_or_stale` 和 `provenance.warnings`。跨境额度未知时不可杜撰。
- 日常简报先写今天是否需操作和主要原因，再列至多四类资产的当前与目标、必要交易、风险和数据日期。保留 `report_id` 供追溯。禁止生成自动下单、杠杆、做空、个股建议或未经请求的调度。

## 只有明确授权才能改账

- 仅以用户确认的实际流水和成交单为准。模拟、订单计划、新闻、行情网页均不构成入账授权。先看 `./sm ledger schema` 和 `./sm preferences show` 的版本。通过标准输入传 JSON，固定用户提供的唯一 ID。先 `./sm ledger add --snapshot <快照ID> --dry-run`，核对后对相同载荷运行 `./sm ledger add --snapshot <快照ID> --revision <预演返回的版本>`。重试沿用同一 ID，冲正使用 `void` 和新 ID。冲突时重新读取，禁止覆盖。
- 003376 用 `subscribe` 记录实际含费扣款，用 `redeem` 记录扣费后待到账金额，均按确认书的净值计价日填写。核对 `pending_redemptions`，只在到账已获确认时另记 `settle`，`ref` 为原赎回 ID。场外期初份额最多两位小数。平台明确按除息日净值将实际红利全额转为份额时用 `reinvest`，同笔不得再记 `dividend`。分红与赎回到账均不得重复计为外部入金。
- 只有用户要求永久修改偏好才调用 `./sm preferences set --revision <版本>`。该命令替换整份偏好，保留用户未要求修改的其他字段。一次性情景使用命令参数。
- 详见仓库 `docs/steadymix/guide.md`、`docs/steadymix/research.md`、`docs/steadymix/retail.md`。备份、恢复和迁移只在用户明确授权下执行，使用仓库外的私有位置。私有备份未经加密。
