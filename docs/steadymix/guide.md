# SteadyMix 使用手册

面向个人的人民币资产配置工具。每次命令启动一个进程，读取市场和私人状态，返回一份结果后退出。默认不需要任何账户、订阅或付费 API。没有常驻服务、内置调度、券商连接或下单功能。

先区分两件事。**想了解策略**可以直接使用空账本。**想了解自己的持仓、调仓和收益**需要先配置私有存储，录入真实期初或实际流水。空账本的示例金额不代表个人财务状况。

## 1. 安装和第一次运行

在 Codex Cloud 选择 `Woo-kk/SteadyMix` 的 `steadymix-v1` 分支。进入含 `sm` 的仓库根目录。已经配置好的工作区可从 `doctor` 开始。全新 Linux x86_64 环境需要 `uv`、Python 3.12、GCC/G++ 和可访问 PyPI 的网络。安装脚本使用本地 `.venv`、固定版本约束、已有的 Eigen 头文件和上游 C++ 扩展。其他平台未经本项目验证。

```bash
umask 077
./scripts/setup-steadymix
./sm doctor
./sm update
./sm analyze --offline --compare --text
./sm analyze --offline --contribution 10000 --text
./sm backtest --offline --text
```

- `doctor` 检查本地 Riskfolio、CLARABEL 和实际存储。应看到 `repository_build=true`、`solver=CLARABEL`。新库 `cache=null`、`ledger_initialized=false` 正常。`doctor` 不联网抓行情，会初始化空表。
- `update` 下载公开市场数据，成功后缓存。`--sources` 附原始响应 URL 与 SHA-256。`as_of` 是实际收盘日，北京时间 16 点前不纳入当日 K 线。`fetched_at` 是采集开始时间。检查 `warnings` 和 `freshness_block`。
- `analyze` 等分析命令默认重新抓取行情并保存报告。日常每批联网一次即可，后续使用 `--offline` 读取最新本地或共享快照。要严格复现同一批结果，用 `--snapshot <完整快照ID>`。`--market-file` 可读仓库外的导出文件。这三个选项互斥。`--no-save` 跳过报告写入，联网刷新仍会缓存。
- 默认标准输出是一份 JSON，退出码 0 表示成功。错误返回 `ok=false`、`error` 和退出码 2，详细依赖诊断可能在标准错误。`--text` 提供中文摘要或格式化 JSON。使用 `./sm --help` 和各子命令的 `--help` 查询选项。所有金额为人民币元，权重、收益率和回撤为小数。百分比阈值与基点在字段名及下文说明。
- 全天都能查询。需要执行建议时，优先在净值公布后的次日上午、交易前运行。16 点后若当日净值尚未更新，等待净值确认再刷新。周末按上一工作日处理。系统没有完整的未来节假日表，法定假日和复市首日可能继续拦截，宁可等到下一次完整收盘。

<a id="storage"></a>
## 2. 私有存储与 Cloud 任务共享

**先决定存储，再录入个人记录。** 每个实例面向一个人、一个组合。默认 SQLite 和配置后的 PostgreSQL 是两份独立状态，不会自动合并。

| 场景 | 行为 |
|---|---|
| 当前机器使用 | 默认 `~/.local/share/steadymix/steadymix.sqlite3`。可把 `STEADYMIX_HOME` 设为仓库外的私有绝对目录，目录权限 0700，文件权限 0600。适合单机、试算和研究。不能假设全新 Cloud 任务能读到此磁盘。 |
| Dot、Codex 不同任务共同使用 | 在可信任务的私有运行时环境绑定同一个 `STEADYMIX_DATABASE_URL`，再设 `STEADYMIX_REQUIRE_SHARED=1`。缺失变量、连接或证书检查失败会直接报错。 |
| 仅离线复现实验 | 指定 `--market-file /私有目录/market.json.gz`。普通 `backtest` 和 `study` 使用项目策略文件，不读取个人持仓或私人费率。 |

### 共享库开通清单

1. 在自己的受信服务中创建私有 PostgreSQL 数据库或专用 schema。小型托管实例即可，核对服务条款、备份保留、出站连接和暂停策略。应用不需要超级用户。仅授予专用角色连接、在其私有 schema 建表及读写本应用表的权限，使用安全的默认 `search_path`。不同家庭成员使用独立数据库和角色。
2. 在 Cloud 私有运行时变量或密钥设置中保存服务商给出的 PostgreSQL 连接 URI，变量名为 `STEADYMIX_DATABASE_URL`。使用单一主机名、证书匹配的域名与 `sslmode=verify-full`。默认使用系统信任根。自签 CA 需提供 `sslrootcert` 指向仓库外的受信 CA 文件。连接参数按 URI 要求转义。使用带 TLS 的直连或支持事务的连接池。只在安装阶段可用的密钥无法支持运行时查询。
3. 将 `STEADYMIX_REQUIRE_SHARED` 设为 `1`。只让审查过的分支和私人任务访问此变量。不要把 URI 粘贴到对话、命令、配置文件、Issue、公开 CI 或日志。切勿在不受信任的 PR 中注入私有凭证。
4. 在两个独立任务运行 `./sm doctor` 和 `./sm preferences show`。确认 `storage=postgresql`，两边能看到同一偏好和版本。空库的版本可能相同，首次保存报告后还应在另一任务用 `./sm history --id <报告ID>` 验证共享。若数据库未配置，明确报告无法访问个人账户。
5. 表 `sm_account` 保存唯一账本与偏好，`sm_runs` 保存不可覆写的报告，`sm_markets` 保留最近 32 个压缩行情快照。报告按内容去重，重复计算可能返回相同 ID。报告不会随行情缓存过期，但复算旧版本要另存对应市场文件、软件版本及当时的账本。写入使用短事务、行锁或 SQLite 写锁与账本版本检查。

**隐私边界**　市场适配器仅请求程序预定义的公开产品与指标，不发送个人持仓、资金、限制、偏好或凭证。数据库及备份在应用层仅做压缩和校验，不提供额外的静态加密。请使用受信的加密存储和最小权限。Linux 下工具会拦截直接重定向私人结果至本仓库，也拒绝在仓库内读写备份和行情文件。管道、剪贴板、终端日志及外部脚本仍由操作者负责。先执行 `umask 077`，私人文件一律放在仓库外，避免身份信息作为流水 ID。

## 3. 日常操作

| 需求 | 命令 |
|---|---|
| 一次刷新，比较当前所有策略 | `./sm analyze --compare` |
| 看当前持仓、目标和应否操作 | `./sm analyze --offline --text` |
| 模拟用新增 1 万元补低配资产 | `./sm analyze --offline --contribution 10000 --text` |
| 试算场外国开债版本，明确选择后使用 | `./sm analyze --offline --profile retail --contribution 10000 --text` |
| 从已到账的入金或分红中最多再投 1 万元 | `./sm analyze --offline --deploy-cash 10000 --text` |
| 临时保留 2 万元可用现金 | `./sm analyze --offline --cash-floor 20000` |
| 提前复核偏离 | `./sm analyze --offline --review-now` |
| 比较风险预算和其他产品 | `./sm analyze --offline --strategy guard --profile extended --compare` |
| 回看历史收盘时的模型与账本 | `./sm analyze --offline --as-of 2025-12-31` |
| 看真实账本业绩、逐日净值 | `./sm performance --offline --text`、`./sm performance --offline --detail` |
| 历史报告 | `./sm history --limit 10`、`./sm history --id <完整报告ID>` |

### 读懂分析结果

顶层包含 `ok`、`schema_version`、`storage`、`command` 和 `data`。先看 `data.as_of`、`ledger_through`、`last_event`、`account_status`、`warnings`。账本日期可以晚于最新已收盘日，例如周末入金。`provenance` 给出市场快照、行情采集时间、参数和代码摘要、依赖版本与账本版本。个人输出只发往授权的私人会话。

- `actual` 是原账户估值，`strategy.weights` 是模型比例。`plan.before` 已包括试算新增金额。`plan.target_amounts` 与 `product_targets` 考虑现金底线及被占用的资金，分配到分。`drift` 为当前占比减目标占比，正值表示超配。`shortfall` 为目标金额减当前金额，正值表示资金缺口。
- `plan.action=unfunded` 表示没有可配置资金。`blocked` 表示历史分析、行情失效或宏观模型缺少信号，不应给出交易清单。`hold` 表示按原因保持或等待，包括区间内、未到复核日、资金不足或成本过高。`review_orders` 是估算的人工复核清单。某一只基金被拦截时，即使其他基金可交易，也要展示 `plan.blocked`。
- 每月首个实际交易日收盘后复核，单类偏离至少 5 个百分点才启动调仓。`wide` 为 10 个百分点。`--review-now` 只提前复核，保留阈值和全部限制。初次建仓、现金底线、模拟新增资金单独判断。`--contribution` 只动用假设增加的资金，不卖出也不改账，已记入的实际入金不可重复叠加。已到账的资金可改用 `--deploy-cash 金额`，仅使用账本中已有的可用现金，不新增本金、不卖出、不动用储备，不会生成实际流水。两种模式互斥。
- `orders` 按先卖后买排列。以下字段适用于场内 ETF。`reference` 为收盘参考价，`price_with_slippage` 为含不利滑点的估算价，`amount` 为估算成交额，`commission` 为佣金，`cash_change` 为含佣净现金变化。`estimated_cost` 已含滑点和佣金。`projected` 为按参考价重估的模拟结果。`contribution_unused` 为未用新增资金。实际成交后先核实可用余额，再重算买入，避免重复执行。
- `cash_floor` 是立即可用现金的绝对底线。未赎回货基、待收分红和在途赎回款按现金类估值，不作为可用余额。检查 `unmet_cash_floor` 和 `fund_redemption_to_review`。能用货基填平缺口时，先核对赎回额度及到账时间。小额缺口有时宜补入现金。更大缺口可能触发提前卖出，整手约束可使卖出金额超过缺口。
- `risk.actual`、`risk.target` 和有拟交易时的 `risk.projected` 分开估计波动、相关性、95% 历史尾部平均损失、方差贡献和历史压力。`historical_stress` 将当前比例放入历史真实连续区间，现金零收益，分红再投，区间内不调仓。它不能代表个人已实现业绩。`macro.observations` 含实际观察期、设定的可用日和过期状态。只有 `used_for_weights=true` 时宏观变量才直接调整权重。

### 小额账户和可选的场外债基

一手 511260 的金额可能超过全部债券预算。`instruments` 中查看每只 ETF 的 `one_lot_value` 和计入摩擦后的 `one_lot_cash_estimate`，再以 `plan.projected.amounts` 判断预计实际分布。`product_values` 包括全部投资产品，`etf_values` 和 `open_end_values` 分列场内和场外市值。整手、费率、现金或流动性不足时，系统保留现金，报告偏差。它不会为凑齐仓位而加杠杆。

可单独试算 `--profile retail`，将债券目标映射到场外广发中债 7–10 年国开债指数 A（003376）。这会引入政策性银行信用、利差和赎回等待风险。请先看[小额资金研究与费用假设](retail.md)。默认仍为 `core`。从早期快照升级后先运行 `./sm update`，旧快照没有该基金。

- `venue=open_end` 的申购指令按 `subscription_total` 总额含费申请，`amount` 是预计净申购金额，`shares` 仅为估算。赎回按 `shares` 申请，`amount` 是预计赎回总额，`redemption_receivable` 为待到账净额，`cash_change` 为零。`commission` 在场外表示申赎费用。没有场内滑点价格。以实际平台的申请截止时间、限额、份额、费用、到账日和可转出余额为准。
- 系统先分配 ETF 整手，再估算场外可申购金额。场外申购不能依赖同日卖出 ETF 回款。提交前需要单独预留申购总额，若成交金额、资金划转或平台状态变化，应重新计算。默认最低交易金额 1,000 元仍生效，基金页面的起点为 10 元。
- 缺少当前净值、状态不明确、费用表变化、当日查询未确认或个人限制都会暂停相关建议。持有期按已知最早的实际申购计价日或期初日保守起算，先扣 15 天确认缓冲，再要求至少 30 天。收益默认按现金分红处理。若场外基金实际按除息日净值将全额红利再投资，用平台已确认的 `reinvest` 流水入账，不能重复记现金。

## 4. 录入流水、对账与复盘

```bash
./sm ledger schema
./sm preferences show
./sm ledger add --offline --dry-run < "$HOME/private/events.json"
```

输入是单一 JSON 对象或非空数组，通过标准输入提供。以下均为**虚构的格式示例**，请按自己的券商账单制作私有文件。不要把示例作为真实流水导入。

**已有资产**可以从可估值的某个收盘日开始。`opening` 必须是首日唯一一条流水，场内份额只填正整数，无持仓用 `{}`。首日按收盘市值视作净投入。此前盈亏无法从期初推断，建议避开尚有在途分红或交易的日期。

```json
{"id":"init-01","date":"2024-01-02","kind":"opening","cash":20000,"money_fund":5000,"shares":{"510300":1000,"511260":100,"518880":200}}
```

**从第一笔资金开始**可用 `deposit` 加真实成交。每条流水必须含唯一 `id`、`date`、`kind`。日期为北京时间 `YYYY-MM-DD`。同日按录入顺序处理，一批全部成功或全部回滚。ID 限 1 至 80 个英文字母、数字和 `_-.`。金额精确至分，成交价可含更多小数。场内成交日期需已有完整收盘记录，价格及份额应能通过该日高低价和成交量核验。实际成交可以有零碎份额，系统建议按整手。

```json
[
  {"id":"in-01","date":"2024-01-02","kind":"deposit","amount":50000},
  {"id":"buy-01","date":"2024-01-03","kind":"buy","code":"510300","shares":1000,"price":3.443,"fee":5},
  {"id":"pay-01","date":"2024-01-23","kind":"dividend","code":"510300","ex_date":"2024-01-18","amount":69}
]
```

| 类型 | 除公共字段外必需的字段 | 记账含义 |
|---|---|---|
| `opening` | `cash, money_fund, shares` | 收盘现金、按面值计的货基余额与产品份额，场外 003376 可精确到 0.01 份 |
| `deposit / withdraw` | `amount` | 正金额的外部入金或出金 |
| `buy / sell` | `code, shares, price, fee` | 实际买卖，`fee` 为实际总费用，可为零 |
| `subscribe` | `code, shares, amount, fee` | 已确认的场外申购，`amount` 为含申购费的实际扣款 |
| `redeem` | `code, shares, amount, fee` | 已确认的场外赎回，`amount` 为扣赎回费后的净额，先列应收 |
| `reinvest` | `code, shares, amount` | 场外全额红利转份额，日期取除息日，填写实际转投金额及新增份额，不动用现金 |
| `settle` | `ref` | 实际到账后填写，`ref` 为赎回流水 ID，整笔确认一次 |
| `interest / expense` | `amount` | 实际利息或单独扣款，影响收益 |
| `fund_in / fund_out` | `amount` | 已确认的货基转入、赎回到账，不改变外部投入 |
| `fund_income` | `amount` | 实际已结转至货基余额的收益 |
| `dividend` | `code, ex_date, amount` | 实际到账净额，匹配对应除息日的应收，只能确认一次 |
| `void` | `ref` | 冲正已存在且未冲正的普通流水，`ref` 为原 ID |

同 ID 同内容自动去重，内容变化会拒绝。预演后核对返回的估值、份额、现金及版本。实际写入用 `./sm ledger add --offline --revision <预演版本> < "$HOME/private/events.json"`。多会话同时工作时再用 `--snapshot` 代替 `--offline` 锁定行情。订正用新 ID 的 `void` 和更正记录一起提交。冲正会重算整段历史，原报告保持不变。`./sm ledger list` 包含原始私有流水，仅在必要时查看。

`subscribe` 和 `redeem` 只记录已确认的场外交易，日期使用申请的净值计价日，金额、费用、份额填平台实际记录。系统核对申购扣款减费、赎回净款加费是否与当日单位净值乘份额一致，允许 0.02 元舍入差异。`settle` 日期必须晚于赎回计价日，核对 `pending_redemptions`，切勿重复录成外部入金。尚未确认的申请或在途转出请在再次分析时人工扣除对应预算或等确认后再操作。

分红按除息前持有份额自动确认为应收，实际到账后手工用 `dividend` 转为可用现金。003376 的 `reinvest` 只支持已确认的无额外费用、按除息日净值转份额的情况，与同笔 `dividend` 互斥。其他转投方式需先向渠道核实。不要再当作入金。场内拆分自动处理。场外折算需另行核对。待确认清单见 `performance.pending_distributions`。货基不会按公开万份收益自动替你入账。对账使用完整收盘单，`cash` 是账本可用口径，`money_fund` 是实际货基余额。格式与期初相同，去掉 `id` 和 `kind`。

```bash
./sm reconcile --offline --no-save < "$HOME/private/statement.json"
./sm performance --offline --text
```

`difference` 为券商减账本。若不一致，核对未成交委托、冻结余额、分红、交割和遗漏流水。程序不会自动填造差额。时间加权净值按日初入金、日末出金剔除外部资金影响，净投入为外部资金净额，累计盈亏为估值减净投入。XIRR 为实际资金加权年化，数值求解未发现唯一根或观察不足一年时留空。个人实际收益准确性依赖完整流水、正确的分红确认与在途资金状态。

## 5. 设置约束

`./sm preferences set --revision <版本> < "$HOME/private/preferences.json"` 会替换**完整偏好**。先读 `preferences show`，保留其他字段。空对象 `{}` 恢复项目默认值。永久偏好示例见下。一次性覆盖用 `--strategy`、`--profile` 或 `--cash-floor`。

```json
{
  "strategy":"steady",
  "profile":"core",
  "trading":{"commission_bp":3,"min_commission":5,"slippage_bp":5,"min_order":1000,"max_cost_bp":60,"cash_floor":20000},
  "no_buy":["513500"],
  "no_sell":[]
}
```

1 bp 为万分之一。默认单笔至少 1000 元，佣金万三且最低 5 元，单边不利滑点 5 bp 并向不利方向取至 0.001 元。总成本超过 60 bp 时跳过，成交额不超过近 20 个交易日成交量乘收盘价的中位数的 1%。只提供估算，个人费率、最小佣金、实际买卖价差、税费和申赎规则可能不同。

`--limits-stdin` 接收 `{"date":"YYYY-MM-DD","buy_caps":{"513500":2000}}`。务必替换为实际当天日期和经核实的每只产品可买金额，额度包含佣金，0 表示禁止。跨境买入还需已确认开放申购、有效净值与溢价合格。场内交易与一级市场申赎是不同渠道，系统采用保守额外限制。QDII 收盘与滞后净值之差并非盘中 iNAV 溢价，仍需在下单前核实。`no_buy` 和 `no_sell` 均优先于计划。

产品组合、计算公式和局限见[研究报告](research.md)。`steady` 是项目默认。切换产品组合时，组合外的既有产品 会按同类资产计入偏差，避免自动清仓换品。请另行核实久期、跟踪标的和币种敞口。未支持的产品不能假冒其他代码。只记录组合的一部分时，所有结论也仅涵盖这部分。

## 6. 研究、备份与故障处理

```bash
./sm backtest --offline --strategies permanent steady erc guard --capital 300000 --text
./sm backtest --offline --strategies steady --capital 10000 --monthly 10000 --text
./sm backtest --offline --profile thirty_year --delay 3 --cost-multiplier 2
./sm study --offline --select-only
./sm study --offline --text
./sm verify-market --start 2012-01-01 --source yahoo --impact
```

`--start` 和 `--end` 限制模拟区间，开始日早于预热完成日时自动后移。`--detail` 包含日净值、信号、成交及追加资金。`--sweep` 仅测试理想化货基收益。`verify-market` 联网比较场内 ETF 缓存与腾讯或 Yahoo Finance 的日期及未复权收盘价，未覆盖的场外产品列于 `outside_exchange_scope`，`--impact` 替换共同日期上的差异价做敏感性分析。核对不会覆盖原快照，应检查 `complete_match` 和各产品差异明细。外部服务限流或缺数据时不要反复密集请求。

```bash
umask 077
mkdir -p "$HOME/private/steadymix"
./sm market-export "$HOME/private/steadymix/market-v1.json.gz"
./sm backup "$HOME/private/steadymix/book-v1.json.gz"
```

备份内含个人账本、偏好和全部历史报告。市场快照单独导出。两者都使用独占创建，已有文件不覆盖，保管返回的 SHA-256。恢复前在独立位置核对文件摘要，保留原库，先将目标指向**空的**私有数据库或目录，再执行下列命令。

```bash
./sm restore "$HOME/private/steadymix/book-v1.json.gz" --market-file "$HOME/private/steadymix/market-v1.json.gz"
./sm doctor
./sm update
./sm performance --offline --text
```

恢复会重放并校验全部账本，快照必须覆盖已录入的成交日期。`--market-file` 只供此次计算，不覆盖缓存。已有流水、偏好或历史报告的目标会拒绝恢复，避免覆盖或合并。若要迁移，先在来源环境备份，再在目标环境恢复。长期保留请另行启用数据库备份，控制详细回测报告体积。

**遇到异常**　核心行情不完整时整次刷新失败，旧快照仍在。可用 `history` 复查旧报告，不能据此宣称今日可交易。可选指标缺失时会有警告，`macro` 在关键数据不可用时禁止生成实时委托。净值、分红和拆分冲突要与基金公告核对。存储连接失败先确认任务是否加载私有运行时变量、证书、网络和数据库可用性，切勿关闭 TLS 或清空数据库。并发冲突须先重读版本和流水，不盲目重试写入。

## 7. Dot / Codex 与验收

仓库内的 [Skill](../../.agents/skills/steadymix/SKILL.md) 可由支持仓库技能的 Codex 发现。Dot 可加载同一份 `SKILL.md` 作为调用指引，或在其既有任务中指定固定分支、可信工作目录和私有变量。系统未替用户创建任何定时任务。建议日常只做一次 `analyze --compare`，用快照 ID 追加情景。没有已确认流水时禁止自动记账。

```bash
.venv/bin/python -m pytest -q tests/steadymix
.venv/bin/python scripts/steadymix/check_workflow.py
```

第二条命令使用真实联网行情和一次性虚构账户，校验跨进程入账、对账、调仓、业绩、备份与恢复。安装可选测试依赖 `uv pip install --python .venv/bin/python pgserver==0.1.4` 后可追加 `--postgres` 测试临时 PostgreSQL。本机临时验证不代表你的远程库已经开通。

架构沿调用流程划分。`cli.py` 编排，`feeds.py` 通过 `Fetch` 适配外部源，`market.py` 提供按时点可见的数据，`strategy.py` 通过 `Strategy` 和 Riskfolio 计算，`trading.py` 与 `funds.py` 共享计划及执行规则，`book.py` 及 `ledger.py` 重放持仓，`store.py` 的 `Repository` 适配两种数据库。`backtest.py`、`research.py`、`diagnostics.py` 与实际账户隔离。参数和已核验的历史事件分别在 `steadymix/policy.toml`、`steadymix/actions.json`。修改策略参数后需重新跑测试与样本外研究。

### 部署前验证共享库客户端

在有 PostgreSQL 服务端二进制文件、OpenSSL 和普通非 root 用户的测试环境，可运行 `.venv/bin/python scripts/steadymix/check_shared.py /本机/PostgreSQL/bin`。它只在本机回环地址创建并关闭一次性测试库，验证受信证书、错误 CA 拦截、同版本并发写入与重启后读取。不会连接已绑定的私人数据库。

SteadyMix 的专用测试与上游所有优化模型的回归测试分开报告。在本次锁定依赖下，未经修改的上游 `539e65f` 和本分支各有相同的 6 项历史权重 CSV 对照失败，涉及经典最小风险、夏普、风险平价、最坏情形、HRP、NCO。保留原版上游代码与测试，不更换参考答案。动态调权仅使用方差风险预算路径，并逐次校验预算、非负和总和约束。详见[验证记录](validation.md)。
