from pathlib import Path
import json,csv,hashlib
R=Path(__file__).resolve().parent
W=R.parent.parent
items=[]
B='baseline'; C='current'
def add(id,title,grade,priority,version,path,anchor,owner,cost,status,remedy):
    p=R/version/path
    lines=p.read_text(encoding='utf-8-sig').splitlines()
    hits=[i+1 for i,s in enumerate(lines) if anchor in s]
    if not hits: raise ValueError((id,path,anchor))
    items.append(dict(id=id,title=title,evidence=grade,priority=priority,version=version,path=path,line=hits[0],anchor=anchor,owner=owner,cost=cost,current_status=status,remedy=remedy))
M='models/SO5DQCP/src/'; F='packages/FuzzySphereCore/src/'; E='experiments/'
add('M01','装配表与最终块同时保留','实测确认','优先',B,M+'blocks.jl','function build_block_lazy_sector',
'Action→sector→transition_sector→transitions；最终块装配后原表仍有强引用。',
'N8 清表减少合并对象图 82,250,744 B，探针 Hx 不变。不是 RSS，也不能和其他条目直接相加。',
'当前 build_block_lazy_sector 默认 strip_transients=true；本轮当前 N6 实测返回表条目为 0，旧问题已在此入口修复。装配峰值仍要另算。',
'保持装配态与执行态分离；需要重建旧接口时显式准备。验收完整 H 作用、谱和多重度，不只测试探针。')
add('M02','family 两套组件工作区加融合 H 工作区','实测确认','优先',B,M+'action.jl','function affine_family',
'family.terms 拥有 Hden/Hpair actions；at(f,V0) 新建融合 action。组件未执行时，其缓冲和反向转置仍驻留。',
'N8 family+active 比 active 单独多 11,226,064 B，其中组件缓冲载荷 6,047,632 B；直接 H 与 at 的探针一致。',
'当前 affine_family/at 仍有同样结构；新的 solve_dqcp_sector 直接构造 BlockAction，绕过这一 family 成本。',
'物理系数/只读计划与可变 workspace 分离；RBM 确需组件时保留计划，工作区按需借用。并发求解不得共享可变 scratch。')
add('M03','反向 action 实体化转置','分配已确认，收益依调用','次优先',B,M+'action.jl','left=reverse ? Matrix',
'每次构造 action 为反向任务创建 Matrix(R′)，由 Contraction.left/right 持有。',
'N6/N8 单 action 中没有重复源身份，不能声称同一 action 有大量相同源复制；family 与活动 action 之间会再次构造。',
'当前 _reverse_transpose! 使用 IdDict 去重，但每个 action 的 cache 独立，跨 action 未共享。',
'先记录唯一矩阵身份/载荷；可比较惰性 transpose 或只读转置缓存。保留 BLAS 布局效率与并发只读约束。')
add('M04','纯单位算符保存为稠密矩阵','静态确认，时间空间权衡','次优先',B,M+'blocks.jl','identities=Dict',
'tasks 持有 Matrix(I,n,n) 作为 spectator 因子，当前同维度在单次构造中共享。',
'每种尺寸需要 8d² B，且以后仍通过普通矩阵收缩处理。不是每个 task 各复制一份。',
'当前 identities 仍为稠密 Matrix；负编号只用于装配引用，最终会物化单位矩阵。',
'为 identity/diagonal 因子增加专用收缩路径，可省存储与乘法；先验证群论归一化，带 sqrt(2J+1) 的单位 RME 不可当裸 I。')
add('M05','矩形算符持有整个 sector 而非最小布局','实测引用确认','优先',B,M+'tensors.jl','struct DensityTensor',
'DensityTensor.source/target 是完整 BlockLazySector；只需要布局的矩形算符也能延长 H tasks 和装配对象寿命。',
'N6 source/target===原 sector；tensor 图 3,739,896 B，sector 图 3,688,488 B，新增 tensor 仅 51,608 B。不是 tensor 复制了 sector，而是引用阻止释放。',
'当前 DensityTensor 和 DensityTensorPlan 仍持有 sector。raw_restore 已能恢复不带 H tasks 的轻量 sector，该路径减轻了问题。',
'定义只读坐标/布局上下文，将 H 执行数据拆出；矩形算符接受最小上下文。恢复后的矩阵元相位和完整作用要相同。')
add('M06','完整 C₂ 急切构造全部伴随荷 action','实测确认，架构成本','优先',B,M+'observables.jl','function so5_casimir',
'SO5Casimir.terms 同时保存各荷通道的 forward/backward；每个 action 自有执行资源。',
'N8 在相关对象图中新增 C₂ 约 133,942,872 B；不同项的共享 Tower 已去重。',
'旧 so5_casimir 接口仍在；新 solve_dqcp_sector 走 streamed C₂。raw_prepare/n8_pipeline 仍可调用旧入口，不能只看新接口推断全项目已修复。',
'按通道处理 C₂，保留所有项之和的完整残差；常驻小群论分解，大计划按需生成。')
add('M07','旧 C₂.mul! 内部仍使用分配型乘法','实测确认','优先',B,M+'observables.jl','function LinearAlgebra.mul!(y::AbstractVector,A::SO5Casimir',
'backward*(forward*x) 创建长向量；ObservableSum 再 real./imag. 并分配各项乘法输出。',
'N6 556维10项，复数输入预热后每次分配654,456–654,680 B，输出仅8,896 B。累计分配并非同时存活量。',
'当前 ObservableSum 已引入 workspace/plan，SO5Casimir._mul_with_workspace! 也已用 temp_k/term_n 与内部 mul! 替代上述外层分配；这是已修复的旧模式。当前生产 solver 另走 streamed 路径，旧数值不能套为当前分配量。',
'内层使用 caller-owned 向量和 mul! 累加；分开测 real/complex、完整 C₂ 和压缩子空间路径。')
add('M08','复数 apply! 仍创建整批实部/虚部矩阵','实测确认','优先',B,F+'operators.jl','function apply!(Y::AbstractMatrix,H,X::AbstractMatrix)',
'实算符+复输入分支调用 apply(H,real.(X))、apply(H,imag.(X))，即使 Y 已由调用方提供仍生成中间矩阵。',
'N6 compact75×4：实 apply! 预热0 B；复数约10,124–10,204 B，输出载荷4,800 B；线性分解误差0。',
'当前通用 operators.jl 仍保留该分支；StridedMatrix 专用 mul! 和其他专用派发不应混算。',
'按列/小批复用实虚 scratch 或原生复数 contraction。核对方法派发与复相位，不得直接丢弃虚部。')
add('M09','IsometryAction 类型提升时临时 full-space 缓冲','静态确认','次优先',B,F+'projection.jl','function LinearAlgebra.mul!',
'若 x 的类型提升超过预建 scratch 类型，source/target 重新 zeros；实 operator+复态调用 apply 又分配。',
'额外长度由 ambient source/target 决定，compact 小不意味着这两块缓冲小；每次都触发则成为热循环流量。',
'当前 projection.jl 保留此行为。常用类型匹配的实数路径会复用原有缓冲。',
'按数据类型建立独立 workspace，或在构造时声明支持的类型；避免一个可变工作区跨并发使用。')
add('M10','矩阵元先形成完整 OVs','实测确认','优先',B,F+'operators.jl','matrix_elements(O, source, target)',
'target.V′ * apply(O,source.V) 先生成 target_dim×source_states 的大临时矩阵，最终输出却只是 target_states×source_states。',
'N6小探针返回128 B，累计分配2,727–2,775 B；大尺寸一般形状为 b*d_target*r_source，而非最终小矩阵大小。',
'当前有 target-row/RHS 分块及专用 Observable 路径，旧问题已改造；预算不包括 caller 的 V 和最终结果，不等于全流程内存上限。',
'核对所有实际算符的 tile 派发和预算；既要避免 full-output fallback，也要确保源向量读取可分块。')
add('M11','labelled 的多份态矩阵、切片、排序副本','静态与分配探针确认','优先',B,E+'raw_helpers.jl','function labelled',
'states.V 外有 copy(V)、HV、CV；B/HB/CB 切片和 V[:,order] 等排序再分配；列残差也创建临时数组。',
'N6四列随机坐标分配探针约2.09 MB，包括 C₂ action；不是本征谱验证，也不能全归因于矩阵复制。主体存储形状为多份 d×r。',
'当前 raw_helpers 仍采用此结构。window.states 被后续元数据访问，原始与标签后的态在诊断/保存阶段可能重叠。',
'按完整近简并簇处理，复用 HV/CV/残差缓冲；视图避免片内复制但仍会持有父矩阵。排序考虑一次性目标输出。')
add('M12','StateSet 构造再次复制已生成的 V','实测确认','优先',B,F+'solvers.jl','StateSet(E,V,residuals; info=',
'便利构造函数 Matrix(V) 无条件创建矩阵。调用方刚从切片/乘法获得拥有权明确的新矩阵时，又复制一次。',
'N6 75×4矩阵载荷2,400 B，构造分配2,903–2,935 B，实测 state.V !== X。若调用四位置参数内部构造，语义可能不同，不能一概而论。',
'当前便利构造函数仍有复制；lowest_states、take_states 和 spectral_window 的具体构造形式须逐调用检查。',
'区分借用与接管所有权 API；默认隔离语义合理，只有保证以后不修改输入时才安全免拷贝。')
add('M13','最终残差再次生成整批 HV','静态确认','次优先',B,F+'solvers.jl','function _residuals',
'_residuals 的 W=apply(H,V) 在迭代器已有 AVwork 时重新作用全部输出态，再逐列生成差向量。',
'重新完整作用用于独立验收有价值；浪费在所有列同时物化和额外差向量，而不是残差检查本身。',
'当前 _residuals 保留相似实现；新 solver 也有独立终验，其物理职责不能删掉。',
'逐列/小批完整作用，以一个缓冲计算范数；保留独立检查并比较数值误差。')
add('M14','谱窗前缀复制并与缓存的全窗同时保存','静态确认','次优先',B,E+'n8_pipeline.jl','function cached_window',
'cache 保存含guard的完整 StateSet；take_states 返回前缀切片，并经 StateSet 便利构造再次复制。',
'原始cache+发布前缀+labelled结果形成多个 d×r 数组。guard不是浪费，重复保存同一列才是改造对象。',
'当前旧 n8_pipeline 路径仍存在；raw_window 已改为完整states+published_indices，减少这一种前缀复制。',
'保存统一全窗与索引，分析只选择所需列；最终需要独立长期保存时再复制，避免 view 长期钉住更大父数组。')
add('M15','SpectrumCache 按参数点增长而无字节上限','静态确认，按工作负载触发','优先',B,F+'solvers.jl','mutable struct SpectrumCache',
'cache.states[theta] 持有各参数点完整本征向量，cache.family 又持有组件 actions。外层训练数组还可持有同一 StateSet。',
'同一theta替换不是无限追加；不同theta的总成本约 sum(b*d*r_theta)。多个字段引用同一state不能重复计数。',
'当前仍有该缓存接口，无通用字节预算/落盘淘汰。',
'增加按字节和会话生命周期控制，持久化后淘汰；明确被RBM/用户引用的对象不会因删cache条目立即释放。')
add('M16','多 sector、多版本谱与投影同时驻留','静态确认','优先',B,E+'n8_pipeline.jl','spaces=Dict{String,Any}()',
'spaces/caches/initial/states/expanded/source_checked/result 在全流程中保留；写盘不删除引用。',
'完整KK/OPE可能需要交叉数据，但只求原始谱无需全部H、C₂和多个版本谱同时在线。',
'当前原n8流程仍存在；raw分阶段入口提供改造基础，不应把完整分析流程作为裸谱的唯一执行入口。',
'单sector准备—求谱—诊断—保存—释放；后处理按坐标和原始态恢复。共享只读基底，活动求解workspace独立。')
add('M17','后处理一次读入两端全部本征向量','静态确认，格式约束','次优先',B,E+'raw_pipeline.jl','function raw_transition',
'deserialize(source/target) 取回完整两端states；physical_candidates 返回候选列表，可能同时持有多个算符计划。',
'矩阵元分块只能限制中间输出，不能自动减少两端V的驻留；多进程会各有一份。',
'当前raw路径仍整体deserialize；新tile接口不等于out-of-core存储。',
'保留原始E/V、gauge、U等保存合同，评估分块可读格式和每次单候选计划。序列化本身未发现全对象deepcopy，不应虚构复制。')
add('M18','bounded_map 有界worker但收集所有结果','静态确认，按返回类型触发','次优先',B,F+'execution.jl','function bounded_map',
'collect(jobs) 和 results 向量由调度函数持有，完成任务的返回对象一直保留到函数返回。',
'限制并发数只限制活动workspace；若f返回完整谱，结果内存仍随任务总数增长。若只返回路径/摘要，成本很小。',
'当前无计划默认路径已流式读取jobs而不collect；有计划路径要求调用者提供向量。但两种路径仍保存所有返回结果，仍需按返回值判断总内存。',
'worker持久化谱后返回小manifest，或流式消费结果；错误返回也避免捕获整个计算上下文。')
add('M19','Tower 缓存既含小RME也含可丢的簇级结果','静态与当前实测确认','优先',C,M+'tower.jl','mutable struct Tower',
'blocks/hw/state/rme_t/rme_c/pair_scalar Dict 由 Tower 持有；Tower被sector共享。大簇pair_scalar和单味小RME不是同一种生命周期。',
'当前N6 clear_atomic_caches!(t) 前后pair_scalar条目均556；临时清该表使action图减少75,616 B，Hx探针不变。',
'clear_atomic_caches!(t) 参数并未用于清Tower各缓存。其主要作用只是全局pair-create shards；名称不能当成清除了全部物理缓存。',
'按缓存种类和阶段分别报告/释放，最高权gauge必须保存；确认后续observables是否需要重算簇级缓存。')
add('M20','全局角动量标量缓存无会话容量','静态确认，待增长测量','观察',B,F+'angular_momentum.jl','const _CG =',
'模块const _CG/_SIXJ强引用所有已请求key，跨sector/N长期存活。const固定绑定，不会自动使Dict内容不可变或可回收。',
'单值虽小，Dict key/桶开销可能占主要部分；有限任务是否显著需统计，不能称为已证实泄漏。',
'当前仍为全局缓存；本轮未测跨许多N长期增长。',
'保留热点小群论组件但增加字节统计和安全阶段淘汰；共享并发清理必须同步，不在热循环频繁清空。')
add('M21','全局 pair-create 分片缓存及空表容量','当前实测确认','优先',C,M+'channels.jl','const _PAIR_CREATE_SHARDS',
'64个模块级Dict持有矩阵；clear_atomic_caches! 清条目但外层Dict仍全局存活。',
'当前N6 shards对象图657,336→325,416 B，清表后不归零；余量包含Dict容量和容器开销，不能称残留矩阵仍被缓存。',
'solver前/finally有清理；其他构造/分析路径仍可能填充，且没有字节上限。缓存key无基底身份也是后续正确性审核点，不能随意跨gauge共享。',
'把全局缓存变成会话所有权或有界缓存；必要时安全重建空Dict回收容量，先确认锁和在途任务。')
add('M22','小RME组装仍反复生成kron和乘法临时矩阵','实测抽样确认','次优先',B,M+'channels.jl','function cluster_pair_scalar',
'配对求和的Ro*Ri′、群论系数乘kron结果、multiplets字典及sort(collect(...))在内层循环反复构造。',
'N8抽样create/annih返回约12KB，朴素重建分配1.28–1.53MB。12块重建一致只证明该样本，不是全H方案。',
'当前增加pair-create/pair-scalar缓存减少重算，同时造成M19/M21的保留成本；必须合并看时间空间。',
'预存小multiplet列表，mul!累加和受预算scratch；昂贵热块缓存，冷大块按需，保持所有alpha多重度。')
add('M23','矩形算符的伴随重新复制所有因子并创建工作区','静态确认','次优先',B,M+'tensors.jl','function Base.adjoint(A::DensityTensor)',
'adjoint构造blocks列表，每个contraction Matrix(right′)/Matrix(left′)，再tensor_from_blocks分配执行缓冲。',
'同源因子在多个contraction出现时可能重复转置；这里尚未量化唯一源比例，不能套用BlockAction统计。',
'当前 DensityTensor 的该接口仍实体化；ObservableSum/Plan已有专用伴随矩阵元路径，实际代价依派发。',
'伴随计划共享只读因子/惰性转置，执行时借用workspace；同时检查复共轭和输入输出方向。')
add('M24','KK窗口比较反复展开物理投影态','静态确认','次优先',B,E+'n8_pipeline.jl','(;K,K2,projection=p,lifted=',
'project返回lifted=s.V[:,scalars]*p.states.V；raw/improved和不同窗口的result各保存一份展开态。',
'KK小矩阵不是主要风险；全物理维数×保留态的lifted才大。源singlet切片先复制再乘也增加临时量。',
'当前该分析路径仍可触发；KK不是本轮裸谱阶段的前置任务。',
'长期保存原始态引用/文件身份和小混合系数；需要矩阵元时分批组合，保留复系数，不能只留概率。')
add('M25','RBM拼接全部快照并逐列hcat扩展Q','静态确认','次优先',B,F+'reduced.jl','function _snapshot_basis',
'reduced_basis先hcat所有训练态，再_snapshot_basis每接受一列hcat旧Q与新向量；旧Q在复制时仍需可读。',
'逐列扩展累积分配量可随快照秩平方增长；这不是最终Q必须占用的成本。',
'当前仍有该路径；不是主exact-L裸谱必经步骤。',
'先分配最大允许秩并用有效列数管理，按块正交化/分批训练；保持drop_tol、秩和子空间一致。')
add('M26','RBM返回对象保留训练、验证、Q及各HqQ','静态确认，设计权衡','次优先',B,E+'n8_reuse.jl','(;cache,basis,training_states,exact_states',
'exercise_reuse返回cache、basis、训练态、精确验证态和近似态；basis持有family、Q和images。',
'cache与training_states可共享同一state，不是重复复制；但强引用延长寿命。HqQ提高在线速度，属于需预算的缓存。',
'当前接口仍存在，常规只需measurement的调用可不保留完整返回图。',
'将验证报告与可复用模型分开返回；仅需报告时保存后释放态；提供images常驻/按需两种模式并比较总时间。')
add('M27','态追踪和小KK求解中的重复列计算','静态确认，通常次要','观察',B,F+'tracking.jl','function track_subspaces',
'track_subspaces复制current.V、切出两端簇并返回旋转后V；project_small_k对同列HQ*系数分别计算残差和归一化。',
'追踪全V可能较大；KK中的矩阵通常仅低能窗维数，不应把所有小数组优化列为主瓶颈。',
'当前类似；输出新V避免修改原谱本身是合理语义。',
'支持返回旋转矩阵并按需应用；簇内用views和复用乘积。保持不混合不同物理能簇的约束。')
add('M28','Pandya并行化同时保留各lambda的N⁴数组','静态确认','次优先',C,M+'channels.jl','per_lam=Vector',
'每个lambda任务生成Bl四阶数组，全部存入per_lam后再串行重建；不是每个worker只留一个临时块。',
'约N个lambda×N⁴ Float64载荷，另有G/recon。这里N为轨道数；具体重要性要与多体数组比较。',
'当前实现存在，旧版逐lambda累计的峰值结构不同；并行加速引入额外同时驻留。',
'有界批次或每worker局部累加后确定性归并；不可牺牲Pandya系数和重构残差验收。')
add('M29','当前BlockAction复数mul!每次分配四个实向量','当前实测确认','优先',C,M+'action.jl','function LinearAlgebra.mul!(y::AbstractVector{ComplexF64}',
'xr/xi=real./imag.，yr/yi=similar，每次调用新建；y仅是最终输出缓冲。',
'当前N6 556维预热最小18,236 B，实数路径0 B。四个实向量载荷约17,792 B，分配还含头部/调度开销。',
'仍存在；主要实数求谱不触发，但复数插入、通用调用和后处理可触发。',
'为复数路径提供独立可复用scratch，并检验实虚线性组合与并发隔离。')
add('M30','compact求解仍批量lift完整Krylov块并展开全部返回态','静态确认','优先',C,M+'SO5DQCP.jl','function _lift_compact_columns',
'project_casimir回调把V_act全列lift为full_dimension×k；返回时_restore_compact_dqcp_basis再次展开所有态。',
'减少solver坐标维数并不消除full×k的临时峰值；返回结果还失去compact存储优势。单列full残差缓冲本身合理。',
'当前compact=true分支存在；runner默认是否启用另行区分，此条不是说每次运行都发生。',
'Casimir投影按源列/目标行分块；允许保存compact V+U并逐列完整验收。不得以仅压缩残差替代full residual。')
add('M31','新求解器每轮重建candidate/Hcandidate/C残差块','静态确认，需阶段峰值测量','优先',C,F+'solvers.jl','candidate_vectors = Qk * Y',
'Q/AQ常驻之外，每轮candidate_vectors=Qk*Y、H_candidate=AQk*Y，新建若干C_res；重启仍会使用这些结果。',
'若目标候选很多，d可接近当前Krylov秩，不能只用最终nev计内存。临时旧新块重叠取决于活性和GC，未实测RSS。',
'当前solve_nullspace_projected仍有该结构。Q/AQ是算法缓存，不直接定性为浪费。',
'以capacity和阶段管理预分配块，按需要列验证候选；保留目标完整性与简并边界，不能直接少算候选来省内存。')
add('M32','新求解器重启方向反复hcat并二次复制切片','静态确认','优先',C,F+'solvers.jl','retained = target_keep == 0',
'retained与restart_directions反复hcat；Matrix{T}(candidate_vectors[:,...])先切片再构造；directions分支也有拼接。',
'每次拼接复制已有列，总分配超过最终方向块载荷。标准Matrix同类型仍可复制，已由StateSet探针验证该语义。',
'当前存在，最终输出vectors也有相同嵌套切片构造。',
'一次分配上界方向池，用有效列范围填充；最终只做一次所有权明确的输出复制。验证重启选向、随机种子、收敛及完整窗口。')
add('M33','流式C₂每次重建root计划与小群论分解','静态确认，时间空间权衡','优先',C,M+'observables.jl','function _apply_so5_casimir_streamed!',
'每次作用重建generators、shifts、16维Gram分解、target布局、forward/backward计划及u/w；逐通道GC。',
'常驻减少，但反复分配/重算明显；尚未给当前完整C₂单次RSS或时间定量。',
'局部arena已防止历史计划无限积累；它不消除本次重建成本。',
'缓存只读小Gram/root系数与必要布局，有界缓存昂贵计划，复用最大通道向量。缓存key包含基底身份；测总求解而非单matvec。')
add('M34','workspace缓存限制条目数而非字节','静态确认，容量风险','优先',C,F+'memory.jl','mutable struct WorkspaceArena',
'task-local arena.entries与order强引用key和workspace；fallback在长寿命Task内保留，capacity=8。',
'8条记录仍可能各很大，多个task各有8条；key本身也能引用大plan。并非已证实无界泄漏。',
'当前作用域finally会清理，所有权和嵌套隔离已有实现；fallback需要调用者或淘汰触发释放。',
'增加去重字节预算/峰值统计和阶段退出清理，保护正在借用的workspace；不要用WeakKey替代明确所有权后便宣称问题解决。')
add('M35','清表、置nothing和强制GC不能替代解除全部引用','机制澄清与实测','优先',C,M+'cleanup.jl','function clear_atomic_caches!',
'清某个Dict不清同一矩阵的其他引用；局部变量置nothing不影响task-local/global/返回对象中的引用；empty!也可保留容器容量。',
'当前清全局shards后仍有325,416 B容器图；Tower pair_scalar仍556条。没有证据说明所有残留都是泄漏。',
'有GC.gc(false)、sync_purge_memory! full GC和Linux malloc_trim；这些只能处理不可达/可归还部分。',
'先画引用图并改变所有权，再在粗粒度阶段测live heap/RSS/alloc；避免在每个小通道盲目full GC。')
add('M36','调度准入模型不等于实际唯一存活内存','静态确认，统计风险','次优先',C,E+'run_dqcp_sector.jl','function _dqcp_solver_resource_components',
'runner估算solver/context/workspace后准入；某些形状按保守倍数预算，且compact与full路径需分别解释。',
'保守预算可能拒绝可运行任务，低估则可能OOM；这不是直接证实数组浪费。不得把预算数字当RSS。',
'当前有明确准入机制，应该保留并按真实执行阶段校准。',
'报告预测/唯一对象图/Julia分配/进程RSS四列，用同入口分阶段实测修正模型；不通过关掉保护获得所谓优化。')
add('M37','旧多sector入口重复创建相同N的Tower','静态确认','优先',B,E+'n8_pipeline.jl','function prepare_dqcp',
'每次prepare_dqcp(L)调用build_sector而不传共享tower；默认参数Tower(N)为各sector独立创建最高权与RME缓存。',
'群论/单味小组件本可在同一基底约定下共享；四个sector不仅有不同多体大块，也重复了共同单味对象。未量化四空间独占总量。',
'当前model_preparation旧路径仍如此；raw_basis/raw_prepare已通过共同seed统一基底，分进程仍各自读一份但不是同进程重复。',
'同一会话显式共享只读最高权/RME上下文，工作区独立；共享可变缓存要同步，基底gauge一致性比按N碰巧相同更严格。')
add('M38','只取期望值却先生成完整态间Gram矩阵','静态确认','次优先',B,E+'raw_helpers.jl',"E=real.(diag(V'*HV))",
'labelled通过diag(V′HV)、diag(V′CV)取得各列期望值，计算并存储了所有未使用的非对角元素。',
'诊断期望值部分由逐列内积O(d*r)变成完整乘积O(d*r²)和r²输出；近简并簇内部的B′CB仍真正需要，不能一并删。',
'当前raw_helpers保留该语句。',
'最终标签/能量用逐列dot，簇旋转继续使用完整小矩阵；核对复共轭、排序与残差完全相容。')

intro='''# DQCP exact-L／KK 全链路内存审计台账

日期：2026-09-20。任务：先查清并详细记录内存浪费与生命周期问题，不实施生产修复，不以某个 N 能否运行作为判断标准。

## 审计范围与证据等级

基线为 Kimi 前 `c2c0c8cc03129e1f00e83d6240d18a4d8fcee59c`；当前对照为 `kimi-ds-gemini` 的本地工作树快照，包含未提交修改，不能等同 HEAD 或远端部署。来源及每文件 SHA256 在 `review/memory_inventory_20260920/provenance.json`。本轮复制保存了两个版本共83个Julia文件、23,300行，冻结之后在副本上分析；没有修改求解源码。

覆盖 DQCP 基底/装配、H与C₂ action、离散投影、通用求解、谱缓存、KK矩阵元、RBM/态追踪、原始存盘、调度与工作区治理。文件覆盖表另列“重点逐函数审查”和“旁路清点”。O5模型、第三方库内部、远端部署与长期并发压力不在本轮全面审查范围。

**这是一份可复核的已发现问题清单，不是“已证明绝无其他浪费”的证书。** 静态语义能确认分配和强引用，但不能单凭变量名证明运行时峰值；JIT活性、派发、BLAS/LAPACK和GC都可能影响实际表现。条目间存在重叠，不可把每项节省量相加。

证据标为：实测确认、静态确认、设计权衡或待测风险。大数组不自动等于浪费，合理的复用、独立残差检查、完整简并多重态和基底gauge必须保留。“当前仍存在”指相应函数/路径，不表示每个实际任务都调用它。

## Julia机制与本项目的对应关系

Julia赋值通常绑定同一对象；`a=b`不是复制。数组切片、`copy`、`Matrix`转换可能产生新载荷；`view`、`transpose`可共享父对象，节省复制却也延长父数组寿命。`mul!`的感叹号只是约定，内部仍可能分配。应对类型和实际方法派发实测。[Julia性能建议](https://docs.julialang.org/en/v1/manual/performance-tips/)

GC根据可达性回收；仍被sector、Dict、闭包或Task引用的对象不能靠调用GC释放。移除一个绑定不等于解除全部引用。进程RSS还受分配器保留页和外部库影响，和Julia对象载荷不同。[Julia GC说明](https://docs.julialang.org/en/v1/devdocs/gc/)

`Base.summarysize((a,b))`遍历合并对象图，避免把共享对象重复计数；`@allocated`测累计分配流量，不是同时驻留或峰值。预热后测量以排除主要编译开销；本轮采用Julia1.11.7、单Julia线程、BLAS=1。[summarysize定义](https://docs.julialang.org/en/v1/base/base/#Base.summarysize)

## 对象生命周期图

```text
Tower（保存最高权gauge、小RME；含可增长缓存）
  → LazyFourSector（channels、跃迁表）
  → BlockLazySector（最终因子块、H tasks）
  → family/H action（计划、inputs/outputs/scratch）
  → solver（Q/AQ、候选态、残差、重启方向）
  → StateSet/cache（E/V与诊断）
  → labelled（V副本、HV/CV、排序）
  → 原始谱与坐标保存
  → 按需恢复两端态 → 矩形算符 → KK小矩阵 → 混合系数

额外根：全局角动量/配对缓存、Task workspace arena、调度results、
        spaces/initial/states、DensityTensor.source/target。
```

该图中的箭头表示创建或后续使用关系；具体强引用链在每个条目中说明。最重要的阶段边界是装配结束、单sector求解结束、诊断结束和后处理结束。

## 本轮新增测量

| 项目 | 结果 | 边界 |
|---|---|---|
| 基线N8剥离跃迁表 | 对象图减少82,250,744 B；探针Hx差0 | 沿用同日已保存测量；非完整ED |
| 基线N8 family额外保留 | 11,226,064 B；直接H与at探针差0 | 含计划/转置/缓冲，非全属workspace |
| 基线N6 real/complex apply! | 0 B / 最少10,124 B | compact75×4，输出4,800 B |
| 基线StateSet便利构造 | 输入V被复制；最少2,903 B | V载荷2,400 B |
| 基线N6矩形算符引用 | 保留原sector；新增tensor图51,608 B | 合并图计数，未把sector算成复制 |
| 当前N6装配临时表 | 返回时0条 | 默认strip_transients已生效 |
| 当前N6 Tower.pair_scalar | 清atomic前后均556条；另清此表释放75,616 B | 独立临时对象；Hx探针差0 |
| 当前N6实/复BlockAction.mul! | 0 B / 最少18,236 B | 556维，预热后，非RSS |
| 当前N6全局pair shards | 清理前657,336 B；之后325,416 B | 后者含空Dict容量；非仍保留所有矩阵 |

全部新输出见 `allocation_probe.toml` 和 `current_probe.toml`；旧同日测量见 `review/pre_kimi_memory_20260920/`。旧版C₂与当前BlockAction的数字属于不同路径，不直接比较加速或下降比例。

## 台账总览

'''
lines=[intro,'|编号|行为|证据|处理顺序|\n|---|---|---|---|']
for x in items: lines.append(f"|{x['id']}|{x['title']}|{x['evidence']}|{x['priority']}|")
lines.append('\n## 逐项记录\n')
for x in items:
    p=(R/x['version']/x['path']).as_posix()
    counterpart=''
    if x['version']=='baseline':
        cp=R/'current'/x['path']
        if cp.exists():
            anchor=x['anchor']
            if x['id']=='M07': anchor='function _mul_with_workspace!(y::AbstractVector{T}, A::SO5Casimir'
            if x['id']=='M10': anchor='function matrix_elements(O, source, target;'
            ch=[i+1 for i,l in enumerate(cp.read_text(encoding='utf-8-sig').splitlines()) if anchor in l]
            if ch:
                x['current_line']=ch[0]
                counterpart=f"\n- **当前对应代码：**[{x['path']}:{ch[0]}](<{cp.as_posix()}:{ch[0]}>)。"
    lines.append(f"### {x['id']} {x['title']}\n\n- **证据／顺序：**{x['evidence']}；{x['priority']}。\n- **代码锚点：**[{x['version']}/{x['path']}:{x['line']}](<{p}:{x['line']}>)，`{x['anchor']}`。\n- **所有权与触发条件：**{x['owner']}\n- **成本与证据边界：**{x['cost']}\n- **当前版本核对：**{x['current_status']}\n- **后续改造与验收：**{x['remedy']}\n")
    if counterpart: lines.append(counterpart+'\n')
lines.append('''
## 已排除或不能直接认定为浪费的现象

1. `s.channels === s.transition_sector.channels` 是共享引用；cache与训练数组也可共享StateSet。分别相加summarysize会重复统计。
2. 实数H热循环已实测0 B，不应为了“零分配”重复改造已经复用良好的路径。
3. Q/AQ、重正交化与guard态有真实算法作用。删HQ、少算候选、缩小窗口或删简并伙伴都不是纯内存修复。
4. `raw_coordinates`只保存坐标，`raw_restore`能重建不带H tasks的sector，这是已经存在的正确分层。保存接口不是必然把整个Hamiltonian写盘。
5. `serialize(path,value)`直接写文件；未见先把全部数据转成巨型IOBuffer的证据，不能未经测量就说序列化复制整对象。`deserialize`整体载入是另一回事。
6. full SVD用于取得完整零空间可能是数学需要；不能直接改thin SVD后漏掉零空间。小维dense oracle有限制，且只作参考，不属于生产稠密H泄漏。
7. 当前`canonical_qr`在100×4输入上，`Matrix(F.Q)`实测为100×4，**不是100×100**。其后切片仍可能复制，但不能误报隐含n²矩阵。
8. 局部Dict作为构造索引，函数返回后若无引用可以回收；其中矩阵被task引用则继续存在是正常。作用域结束时也不保证RSS立即回落。
9. 当前canonical block装配已经按数学key归并，不能沿用早期“每线程重复大块”的结论。并行任务自己的可变scratch通常必须隔离。
10. 报错路径、Task和native库是否造成长期增长尚未做压力实验；目前不能声称已证实真正持续泄漏。

## 分阶段修复顺序与测量合同

第一阶段处理无用驻留：M01/M02/M05/M19/M21，先核对实际入口是否已有修复。第二阶段处理整批复制与热分配：M07–M14/M29/M30/M32。第三阶段改缓存和任务生命周期：M15–M18/M24–M26/M33–M35。最后再考虑稠密单位因子、Pandya和小组件细节的时间空间取舍。

每项修复都记录：固定源码SHA、入口、N/L/荷/character/耦合、线程数、请求态数、容差、窗口、阶段唯一对象图、累计分配、GC耗时、进程峰值RSS、完整总时间。优先局部作用与独立小空间谱对照，再比较同物理任务；不以PASS数量替代物理一致性。

保存合同维持：基底gauge与身份、通道顺序、U或compact映射、原始E/V、物理参数、H/C₂完整残差、guard及partial/closed状态、源码/依赖版本。KK后算，不能因为延期后处理而丢掉恢复所需信息。

## 尚未完成的动态审计

- 多线程/多参数长时间运行，观察live heap和唯一对象图是否持续增长；区分固定缓存暖机与泄漏。
- 对当前solver的候选/重启/Casimir投影做分阶段峰值及调用栈采样。
- tile路径的每种算符派发、同时源/目标V驻留、写盘与恢复峰值。
- 连续创建/销毁sector、异常退出与取消后的Task/TLS/global根检查。
- 已量化测试以单线程N6/N8为主；没有完整谱修复回归、生产修复、集群任务或跨平台RSS结论。

## 交付文件

本报告之外：`issues.csv`便于筛选排序；`issues.json`为逐项机器可读记录；`coverage.csv`为文件范围清点；`provenance.json`含精确源版本和SHA256；`baseline/`与`current/`为审计快照；两份Julia探针及其TOML结果可本地复核。所有文件位于 `review/memory_inventory_20260920/`，不会改变生产源码。
''')
out=W/'docs'/'DQCP全链路内存审计台账_20260920.md'
out.write_text('\n'.join(lines),encoding='utf-8')
(R/'issues.json').write_text(json.dumps(items,ensure_ascii=False,indent=2),encoding='utf-8')
with (R/'issues.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for x in items for k in x)));w.writeheader();w.writerows(items)
prov=json.loads((R/'provenance.json').read_text(encoding='utf-8'))
anchors={(x['version'],x['path']) for x in items}
with (R/'coverage.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f);w.writerow(['version','path','lines','sha256','review_scope'])
    for x in prov['files']:
        scope='重点逐函数审查，含台账锚点' if (x['version'],x['path']) in anchors else '关联结构与调用清点，非全文件逐行审查'
        w.writerow([x['version'],x['path'],x['lines'],x['sha256'],scope])
print(json.dumps(dict(issues=len(items),report=str(out),characters=len(out.read_text(encoding='utf-8'))),ensure_ascii=False))
