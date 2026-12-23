// AgeCheck 查看器：哈希路由的单页应用。数据来自 data/index.json、data/tissue/*.json、data/genes.json（由 tools/build_viewer_db.py 预计算）；
// 原始表达散点走本地服务的 /api/expr（需要本地 GTEx 数据，没有时提示）。
(function () {
  const C = window.Charts, esc = C.esc, $ = s => document.querySelector(s);
  // 少量补充词条（I18N 之外）
  const EXTRA = {
    'zh-CN': { pv_good: '活人站在校正后一侧（高于随机水平）', pv_bad: '活人站在已发表一侧（低于随机水平）', pv_unc: '与随机水平无差别', pv_nobase: '缺随机基线（旧版结果，请用新版重新复查）', chance: '随机', col_list_living: '名单与活人一致', rH: '高', rM: '中', rL: '低', flips_in: '在 {k} 个组织中方向被翻转', open_tissue: '打开组织页', genes_n: '{n} 个基因', no_gene: '没有找到这个基因（只收录在 ≥3 个组织中测到的基因）。', flipped_genes: '被翻转的基因', imported: '已导入 {n} 行（仅本次浏览有效）', both_sig: '两边都明显', pick: '选择', group: '分组' },
    'zh-TW': { pv_good: '活人站在校正後一側（高於隨機水準）', pv_bad: '活人站在已發表一側（低於隨機水準）', pv_unc: '與隨機水準無差別', pv_nobase: '缺隨機基線（舊版結果，請用新版重新複查）', chance: '隨機', col_list_living: '名單與活人一致', rH: '高', rM: '中', rL: '低', flips_in: '在 {k} 個組織中方向被翻轉', open_tissue: '打開組織頁', genes_n: '{n} 個基因', no_gene: '沒有找到這個基因（只收錄在 ≥3 個組織中測到的基因）。', flipped_genes: '被翻轉的基因', imported: '已匯入 {n} 行（僅本次瀏覽有效）', both_sig: '兩邊都明顯', pick: '選擇', group: '分組' },
    en: { pv_good: 'Living data side with adjustment (above chance)', pv_bad: 'Living data side with the published direction (below chance)', pv_unc: 'Not different from chance', pv_nobase: 'No chance level (older result; rerun with this version)', chance: 'chance', col_list_living: 'List agrees with living', rH: 'High', rM: 'Medium', rL: 'Low', flips_in: 'Direction flips in {k} tissue(s)', open_tissue: 'Open tissue page', genes_n: '{n} genes', no_gene: 'Gene not found (only genes measured in ≥3 tissues are included).', flipped_genes: 'Flipped genes', imported: 'Imported {n} rows (this session only)', both_sig: 'significant in both', pick: 'Select', group: 'Group' },
    ja: { pv_good: '生体は補正後側（偶然水準より高い）', pv_bad: '生体は既報側（偶然水準より低い）', pv_unc: '偶然水準と差なし', pv_nobase: '偶然水準なし（旧版の結果。本版で再実行してください）', chance: '偶然', col_list_living: 'リストと生体の一致', rH: '高', rM: '中', rL: '低', flips_in: '{k} 組織で方向が反転', open_tissue: '組織ページへ', genes_n: '{n} 遺伝子', no_gene: '遺伝子が見つかりません（3組織以上で測定された遺伝子のみ）。', flipped_genes: '反転した遺伝子', imported: '{n} 行を読み込みました（このセッションのみ）', both_sig: '両方で有意', pick: '選択', group: 'グループ' },
    ko: { pv_good: '생체가 보정 후 지지(우연 수준보다 높음)', pv_bad: '생체가 기존 방향 지지(우연 수준보다 낮음)', pv_unc: '우연 수준과 차이 없음', pv_nobase: '우연 수준 없음(이전 결과, 이 버전으로 다시 실행)', chance: '우연', col_list_living: '목록-생체 일치', rH: '높음', rM: '중간', rL: '낮음', flips_in: '{k}개 조직에서 방향 반전', open_tissue: '조직 페이지 열기', genes_n: '유전자 {n}개', no_gene: '유전자를 찾을 수 없습니다(3개 이상 조직에서 측정된 유전자만).', flipped_genes: '반전된 유전자', imported: '{n}행 가져옴(이번 세션만)', both_sig: '양쪽 유의', pick: '선택', group: '그룹' },
    es: { pv_good: 'Los datos en vivo apoyan la corrección (por encima del azar)', pv_bad: 'Los datos en vivo apoyan la dirección publicada (por debajo del azar)', pv_unc: 'No difiere del azar', pv_nobase: 'Sin nivel de azar (resultado antiguo; vuelva a ejecutar)', chance: 'azar', col_list_living: 'Lista coincide con en vivo', rH: 'Alta', rM: 'Media', rL: 'Baja', flips_in: 'Se invierte en {k} tejido(s)', open_tissue: 'Abrir tejido', genes_n: '{n} genes', no_gene: 'Gen no encontrado (solo genes medidos en ≥3 tejidos).', flipped_genes: 'Genes invertidos', imported: '{n} filas importadas (solo esta sesión)', both_sig: 'significativo en ambos', pick: 'Elegir', group: 'Grupo' },
    fr: { pv_good: 'Les données in vivo soutiennent la correction (au-dessus du hasard)', pv_bad: 'Les données in vivo soutiennent la direction publiée (sous le hasard)', pv_unc: 'Pas différent du hasard', pv_nobase: 'Sans niveau du hasard (ancien résultat ; relancer)', chance: 'hasard', col_list_living: 'Liste en accord avec in vivo', rH: 'Haute', rM: 'Moyenne', rL: 'Basse', flips_in: 'Inversé dans {k} tissu(s)', open_tissue: 'Ouvrir le tissu', genes_n: '{n} gènes', no_gene: 'Gène introuvable (seuls les gènes mesurés dans ≥3 tissus).', flipped_genes: 'Gènes inversés', imported: '{n} lignes importées (cette session)', both_sig: 'significatif des deux côtés', pick: 'Choisir', group: 'Groupe' },
    de: { pv_good: 'Lebenddaten stützen die Korrektur (über Zufallsniveau)', pv_bad: 'Lebenddaten stützen die publizierte Richtung (unter Zufallsniveau)', pv_unc: 'Nicht vom Zufall verschieden', pv_nobase: 'Kein Zufallsniveau (älteres Ergebnis; neu berechnen)', chance: 'Zufall', col_list_living: 'Liste stimmt mit Lebend überein', rH: 'Hoch', rM: 'Mittel', rL: 'Niedrig', flips_in: 'Umgekehrt in {k} Gewebe(n)', open_tissue: 'Gewebe öffnen', genes_n: '{n} Gene', no_gene: 'Gen nicht gefunden (nur Gene aus ≥3 Geweben).', flipped_genes: 'Umgekehrte Gene', imported: '{n} Zeilen importiert (nur diese Sitzung)', both_sig: 'beidseitig signifikant', pick: 'Wählen', group: 'Gruppe' },
    pt: { pv_good: 'Dados in vivo apoiam a correção (acima do acaso)', pv_bad: 'Dados in vivo apoiam a direção publicada (abaixo do acaso)', pv_unc: 'Não difere do acaso', pv_nobase: 'Sem nível do acaso (resultado antigo; execute novamente)', chance: 'acaso', col_list_living: 'Lista concorda com in vivo', rH: 'Alta', rM: 'Média', rL: 'Baixa', flips_in: 'Invertido em {k} tecido(s)', open_tissue: 'Abrir tecido', genes_n: '{n} genes', no_gene: 'Gene não encontrado (só genes medidos em ≥3 tecidos).', flipped_genes: 'Genes invertidos', imported: '{n} linhas importadas (só esta sessão)', both_sig: 'significativo em ambos', pick: 'Escolher', group: 'Grupo' },
    ru: { pv_good: 'Прижизненные данные за коррекцию (выше случайного уровня)', pv_bad: 'Прижизненные данные за опубликованное направление (ниже случайного уровня)', pv_unc: 'Не отличается от случайного', pv_nobase: 'Нет уровня случайности (старый результат; пересчитайте)', chance: 'случайно', col_list_living: 'Список совпадает с прижизн.', rH: 'Высокая', rM: 'Средняя', rL: 'Низкая', flips_in: 'Смена направления в {k} тканях', open_tissue: 'Открыть ткань', genes_n: '{n} генов', no_gene: 'Ген не найден (только гены, измеренные в ≥3 тканях).', flipped_genes: 'Сменившие направление гены', imported: 'Импортировано {n} строк (только эта сессия)', both_sig: 'значимы в обеих', pick: 'Выбрать', group: 'Группа' }
  };
  // 学术版式用词：图表编号、目录分组、图注
  const ACAD = {
    'zh-CN': { fig: '图', tab: '表', grp_browse: '数据浏览', grp_evidence: '证据', grp_tools: '分析与说明', app_tag: '死后组织衰老信号的混杂审查', ov_tab: '各组织审查结果汇总', ov_tab_note: 'ρ：死亡方式分级（0 呼吸机 … 4 缓慢死亡）与年龄的斯皮尔曼相关。相似度：校正前后逐基因年龄效应的排名相关。衰老基因：FDR < 0.05。判定依据有可靠活人参照的组织；其余组织只报告两版差异。点击行查看详情。', ov_fig: '死亡方式与年龄的纠缠程度，及其与校正前后结果差异的关系', ov_fig_note: '每个点为一个 GTEx 组织；颜色表示判定。点击点查看该组织。', t_fig1: '各年龄段的死亡方式构成', t_fig2: '各种处理方式相对“不处理”的一致性变化（ΔM1）', t_fig2_note: '点为 ΔM1，横线为按捐献者重抽 200 次的 95% 区间；0 线右侧表示更接近活人参照。', t_fig3: '校正前后逐基因年龄效应', t_fig3_note: '每个点为一个基因；对角虚线为两版相等。橙色为显著基因中方向被校正翻转者。点击点查看该基因。', t_tab1: '基因年龄效应', t_tab2: '六种处理方式与活人参照的一致性（M1）', all_tissues: '全部组织', n_tissues: '{n} 个组织' },
    'zh-TW': { fig: '圖', tab: '表', grp_browse: '資料瀏覽', grp_evidence: '證據', grp_tools: '分析與說明', app_tag: '死後組織衰老訊號的混雜審查', ov_tab: '各組織審查結果彙總', ov_tab_note: 'ρ：死亡方式分級與年齡的斯皮爾曼相關。相似度：校正前後逐基因年齡效應的排名相關。衰老基因：FDR < 0.05。點擊列查看詳情。', ov_fig: '死亡方式與年齡的糾纏程度，及其與校正前後結果差異的關係', ov_fig_note: '每個點為一個 GTEx 組織；顏色表示判定。', t_fig1: '各年齡段的死亡方式構成', t_fig2: '各種處理方式相對「不處理」的一致性變化（ΔM1）', t_fig2_note: '點為 ΔM1，橫線為重抽 200 次的 95% 區間。', t_fig3: '校正前後逐基因年齡效應', t_fig3_note: '每個點為一個基因；橙色為方向被校正翻轉者。', t_tab1: '基因年齡效應', t_tab2: '六種處理方式與活人參照的一致性（M1）', all_tissues: '全部組織', n_tissues: '{n} 個組織' },
    en: { fig: 'Figure', tab: 'Table', grp_browse: 'Browse', grp_evidence: 'Evidence', grp_tools: 'Analysis & notes', app_tag: 'Confounding audit of aging signals in post-mortem tissue', ov_tab: 'Audit summary by tissue', ov_tab_note: 'ρ: Spearman correlation between Hardy scale (0 ventilator … 4 slow death) and age. Similarity: rank correlation of per-gene age effects before vs. after adjustment. Aging genes: FDR < 0.05. Verdicts use reliable living benchmarks; other tissues report both versions. Click a row for details.', ov_fig: 'Link between manner of death and age, and the difference between unadjusted and adjusted results', ov_fig_note: 'Each point is a GTEx tissue, coloured by verdict. Click a point to open the tissue.', t_fig1: 'Manner of death by age group', t_fig2: 'Change in concordance with living benchmarks relative to H1', t_fig2_note: 'Points are the change in concordance relative to H1; lines are 95% intervals from 200 donor bootstraps. Right of zero means closer to living tissue.', t_fig3: 'Per-gene age effects before and after adjustment', t_fig3_note: 'Each point is a gene; dashed diagonal marks equality. Orange: significant genes whose direction flips. Click a point to open the gene.', t_tab1: 'Per-gene age effects', t_tab2: 'Concordance of six models with living benchmarks', all_tissues: 'All tissues', n_tissues: '{n} tissues' },
    ja: { fig: '図', tab: '表', grp_browse: '閲覧', grp_evidence: 'エビデンス', grp_tools: '解析と説明', app_tag: '死後組織における老化シグナルの交絡監査', ov_tab: '組織別の監査結果', ov_fig: '死亡様式と年齢の交絡と、補正前後の結果の差', t_fig1: '年齢層別の死亡様式', t_fig2: '各処理法の一致度の変化（ΔM1）', t_fig3: '補正前後の遺伝子別年齢効果', t_tab1: '遺伝子別年齢効果', t_tab2: '6 処理法と生体基準の一致度（M1）' },
    ko: { fig: '그림', tab: '표', grp_browse: '탐색', grp_evidence: '근거', grp_tools: '분석 및 설명', app_tag: '사후 조직 노화 신호의 교란 점검', ov_tab: '조직별 점검 결과', ov_fig: '사망 방식–나이 얽힘과 보정 전후 결과 차이', t_fig1: '연령대별 사망 방식', t_fig2: '처리 방식별 일치도 변화(ΔM1)', t_fig3: '보정 전후 유전자별 나이 효과', t_tab1: '유전자별 나이 효과', t_tab2: '6가지 처리와 생체 기준의 일치도(M1)' },
    es: { fig: 'Figura', tab: 'Tabla', grp_browse: 'Explorar', grp_evidence: 'Evidencia', grp_tools: 'Análisis y notas', app_tag: 'Auditoría de confusión en señales de envejecimiento de tejido post mortem', ov_tab: 'Resumen de la auditoría por tejido', ov_fig: 'Entrelazamiento muerte–edad y diferencia entre resultados sin corregir y corregidos', t_fig1: 'Forma de muerte por grupo de edad', t_fig2: 'Cambio de concordancia respecto a no tratar (ΔM1)', t_fig3: 'Efectos de la edad por gen antes y después de corregir', t_tab1: 'Efectos de la edad por gen', t_tab2: 'Concordancia (M1) de seis tratamientos con referencias en vivo' },
    fr: { fig: 'Figure', tab: 'Tableau', grp_browse: 'Explorer', grp_evidence: 'Éléments', grp_tools: 'Analyse et notes', app_tag: 'Audit des facteurs de confusion du vieillissement dans les tissus post-mortem', ov_tab: 'Synthèse de l’audit par tissu', ov_fig: 'Intrication décès–âge et écart entre résultats non corrigés et corrigés', t_fig1: 'Mode de décès par tranche d’âge', t_fig2: 'Variation de l’accord par rapport à l’absence de traitement (ΔM1)', t_fig3: 'Effets de l’âge par gène avant et après correction', t_tab1: 'Effets de l’âge par gène', t_tab2: 'Accord (M1) des six traitements avec les références in vivo' },
    de: { fig: 'Abbildung', tab: 'Tabelle', grp_browse: 'Durchsuchen', grp_evidence: 'Evidenz', grp_tools: 'Analyse & Hinweise', app_tag: 'Confounding-Prüfung von Alterungssignalen in Post-mortem-Gewebe', ov_tab: 'Prüfergebnisse nach Gewebe', ov_fig: 'Verflechtung Todesart–Alter und Unterschied zwischen unkorrigierten und korrigierten Ergebnissen', t_fig1: 'Todesart nach Altersgruppe', t_fig2: 'Änderung der Übereinstimmung gegenüber keiner Behandlung (ΔM1)', t_fig3: 'Genweise Alterseffekte vor und nach Korrektur', t_tab1: 'Genweise Alterseffekte', t_tab2: 'Übereinstimmung (M1) der sechs Verfahren mit Lebend-Referenzen' },
    pt: { fig: 'Figura', tab: 'Tabela', grp_browse: 'Explorar', grp_evidence: 'Evidência', grp_tools: 'Análise e notas', app_tag: 'Auditoria de confusão em sinais de envelhecimento de tecido post mortem', ov_tab: 'Resumo da auditoria por tecido', ov_fig: 'Entrelaçamento morte–idade e diferença entre resultados sem e com correção', t_fig1: 'Forma de morte por faixa etária', t_fig2: 'Variação da concordância em relação a não tratar (ΔM1)', t_fig3: 'Efeitos da idade por gene antes e depois da correção', t_tab1: 'Efeitos da idade por gene', t_tab2: 'Concordância (M1) dos seis tratamentos com referências in vivo' },
    ru: { fig: 'Рисунок', tab: 'Таблица', grp_browse: 'Обзор', grp_evidence: 'Доказательства', grp_tools: 'Анализ и справка', app_tag: 'Проверка смешения сигналов старения в посмертных тканях', ov_tab: 'Сводка проверки по тканям', ov_fig: 'Связь способа смерти с возрастом и различие результатов до и после коррекции', t_fig1: 'Способ смерти по возрастным группам', t_fig2: 'Изменение согласия относительно отсутствия коррекции (ΔM1)', t_fig3: 'Эффекты возраста по генам до и после коррекции', t_tab1: 'Эффекты возраста по генам', t_tab2: 'Согласие (M1) шести методов с прижизненными эталонами' }
  };
  for (const k in ACAD) EXTRA[k] = Object.assign(EXTRA[k] || {}, ACAD[k]);
  Object.assign(EXTRA['zh-CN'], { src_line: '数据来源：GTEx v10；活人参照见“活人基准”页' });
  Object.assign(EXTRA['zh-TW'], { src_line: '資料來源：GTEx v10；活人參照見「活人基準」頁' });
  Object.assign(EXTRA.en, { src_line: 'Source: GTEx v10; living benchmarks are listed under Living benchmarks' });
  // 名单来源（batch 的 list_source 列）：非作者发表名单时在文献复查页标出
  Object.assign(EXTRA['zh-CN'], { ls_candidate: '作者候选或部分名单', ls_reconstructed: '按原文方法独立重建，非作者名单' });
  Object.assign(EXTRA['zh-TW'], { ls_candidate: '作者候選或部分名單', ls_reconstructed: '按原文方法獨立重建，非作者名單' });
  Object.assign(EXTRA.en, { ls_candidate: 'Author candidate or partial list', ls_reconstructed: 'Independently reconstructed; not the authors’ list' });
  const store = { get: k => { try { return localStorage.getItem(k); } catch (e) { return null; } }, set: (k, v) => { try { localStorage.setItem(k, v); } catch (e) { } } };
  const S = { lang: store.get('ac_lang') || pickLang(), index: null, genes: null, tissue: {}, papers: [], expr: {} };
  function pickLang() { const n = (navigator.language || 'en'); if (/^zh-(TW|HK|MO|Hant)/i.test(n)) return 'zh-TW'; if (/^zh/i.test(n)) return 'zh-CN'; const b = n.slice(0, 2); return window.I18N[b] ? b : 'en'; }
  const t = (k, v) => { let s = (window.I18N[S.lang] || {})[k] ?? (EXTRA[S.lang] || {})[k] ?? window.I18N.en[k] ?? EXTRA.en[k] ?? k; if (v) for (const x in v) s = s.split('{' + x + '}').join(v[x]); return s; };
  const zh = () => S.lang.startsWith('zh');
  const tn = n => zh() ? (window.TISSUE_ZH[n] || n) : n;
  const f2 = (x, d = 2) => x == null || !Number.isFinite(+x) ? '—' : (+x).toFixed(d);
  const sg = (x, d = 2) => x == null || !Number.isFinite(+x) ? '—' : ((+x > 0 ? '+' : '') + (+x).toFixed(d));
  const pct = x => x == null || !Number.isFinite(+x) ? '—' : Math.round(x * 100) + '%';
  const nf = x => x == null ? '—' : (+x).toLocaleString(S.lang);
  const rel = r => ({ '高': t('rH'), '中': t('rM'), '低': t('rL') }[r] || r || '—');
  const relCls = r => ({ '高': 'c-good', '中': 'c-warn', '低': 'c-neu' }[r] || 'c-neu');
  const lab = l => ({ '改善': t('improve'), '变差': t('worse'), '无差别': t('nodiff'), '不可用': t('na'), '未重抽': t('na') + ' (nboot = 0)' }[l] || l || '—');
  const labCls = l => ({ '改善': 'c-good', '变差': 'c-bad', '无差别': 'c-neu' }[l] || 'c-neu');
  const DCOL = () => [0, 1, 2, 3, 4].map(k => C.css('--h' + k));
  const help = k => `<span class="help" data-help="${esc(t(k))}">?</span>`;
  // 旧版结果库可能含 NaN / Infinity（Python json 默认写法），读入时换成 null
  const fetchJSON = async u => { const r = await fetch(u); if (!r.ok) throw new Error(r.status + ' ' + u); return JSON.parse((await r.text()).replace(/(?<=[:,\[])\s*-?(NaN|Infinity)(?=\s*[,\]}])/g, 'null')); };
  const getTissue = async slug => S.tissue[slug] || (S.tissue[slug] = await fetchJSON(`data/tissue/${slug}.json`));
  let genesP = null; const getGenes = () => genesP || (genesP = fetchJSON('data/genes.json').then(g => { S.genes = g; g.gi = new Map(g.genes.map((x, i) => [x, i])); return g; }));
  const benchById = id => (S.index.benchmarks || []).find(b => b.id === id) || {};
  const benchLabel = b => zh() ? `${b.label || b.id}` : b.id;
  const TISSUES = () => S.index.tissues;
  const tBySlug = s => TISSUES().find(x => x.slug === s);

  // 判定：用 index 里的 H3 区间与基准可靠程度在前端重算，便于多语言
  function judge(T) {
    const rows = (T.h3 || (T.conc || []).filter(c => c.handling === 'H3')).map(c => {
      const lo = c.lo ?? c.lo95, hi = c.hi ?? c.hi95, id = c.id || c.benchmark;
      return { id, dM1: c.dM1, lo, hi, rel: benchById(id).reliability, v: c.label || (lo > 0 ? '改善' : hi < 0 ? '变差' : (lo == null ? '不可用' : '无差别')) };
    });
    const good = rows.filter(r => r.rel === '高' || r.rel === '中');
    let key, cls;
    if (!rows.length) { key = 'v_nobench'; cls = 'none'; }
    else if (!good.length) { key = 'v_lowonly'; cls = 'neu'; }
    else if (T.choice === 'H3') { key = 'v_H3'; cls = 'good'; }
    else if (T.choice === 'H1') { key = 'v_H1'; cls = 'bad'; }
    else if (good.every(r => r.v === '无差别')) { key = 'v_nodiff'; cls = 'neu'; }
    else { key = 'v_mixed'; cls = 'neu'; }
    const k = T.choice === 'H1' ? good.filter(r => r.v === '变差').length : good.filter(r => r.v === '改善').length;
    const chip = !rows.length ? 'ch_none' : T.choice === 'H3' ? 'ch_H3' : T.choice === 'H1' ? 'ch_H1' : 'ch_both';
    return { key, cls, text: t(key, { k }), chip, rows };
  }
  const chipFor = j => `<span class="chip ${j.cls === 'good' ? 'c-good' : j.cls === 'bad' ? 'c-bad' : j.cls === 'none' ? 'c-neu' : 'c-warn'}">${esc(t(j.chip))}</span>`;
  // 警告文字的多语言映射
  function warnText(w, T) {
    if (zh() && S.lang === 'zh-CN') return w;
    if (w.includes('纠缠')) return t('w_tangled');
    if (w.includes('相关较强')) return t('w_rho');
    if (w.includes('隐变量') || w.includes('PEER')) { const k = (w.match(/(\d+) 份/) || [, '1'])[1]; return t(w.includes('明显不如') ? 'w_pca_h3' : 'w_pca', { k }); }
    if (w.includes('不足 30')) return t('w_small', { g: w.includes('H4') ? t('H4') : t('H5'), h: w.includes('H4') ? 'H4' : 'H5' });
    return w;
  }

  // ---------- 外壳 ----------
  const ICON = {
    overview: '<rect x="3" y="3" width="7" height="7" rx="1.5"/><rect x="14" y="3" width="7" height="7" rx="1.5"/><rect x="3" y="14" width="7" height="7" rx="1.5"/><rect x="14" y="14" width="7" height="7" rx="1.5"/>',
    tissue: '<path d="M12 3c4 3 6 6 6 9a6 6 0 0 1-12 0c0-3 2-6 6-9z"/>',
    gene: '<path d="M7 3c0 6 10 6 10 12s-10 6-10 6M17 3c0 6-10 6-10 12"/><path d="M8 7h8M8 17h8"/>',
    papers: '<path d="M6 3h9l4 4v14H6z"/><path d="M14 3v5h5M9 13h7M9 17h5"/>',
    bench: '<path d="M4 20V10M10 20V4M16 20v-7M22 20H2"/>',
    compare: '<path d="M7 4v16M17 4v16M3 8h8M13 16h8"/>',
    analyze: '<path d="M5 3v18M5 12h4l3-6 3 12 3-6h3"/>',
    about: '<circle cx="12" cy="12" r="9"/><path d="M12 11v6M12 7.5v.5"/>'
  };
  const NAV = [['grp_browse'], ['overview', '#/'], ['tissue', '#/t/'], ['gene', '#/g/'], ['compare', '#/compare'], ['grp_evidence'], ['papers', '#/papers'], ['bench', '#/bench'], ['grp_tools'], ['analyze', '#/analyze'], ['about', '#/about']];
  // 图表编号：每页从 1 开始
  let figN = 0, tabN = 0;
  const capSep = () => zh() || /^(ja)$/.test(S.lang) ? '　' : ' | ';
  // 面板标题已说明内容，图下只放说明与数据来源
  const figcap = (title, note) => `<figcaption>${esc(String(note || title).replace(/[。.．\s]+$/, ''))}${zh() ? '。' : '. '}${esc(t('src_line'))}</figcaption>`;
  const tabcap = title => `<p class="tcap"><b>${esc(t('tab'))} ${++tabN}</b>${capSep()}${esc(title)}</p>`;
  function shell() {
    document.documentElement.lang = S.lang;
    $('#app').innerHTML = `<header class="top"><div class="brand" title="${esc(t('app_tag'))}"><span class="name">AgeCheck</span><span class="ver">0.1</span></div>
      <nav class="nav" id="nav">${NAV.map(([k, h]) => h == null ? `<span class="grp"></span>` : `<a href="${h}" data-k="${k}">${esc(t('nav_' + k))}</a>`).join('')}</nav>
      <div class="spacer"></div>
      <div class="search"><svg viewBox="0 0 24 24" fill="none" stroke-width="2"><circle cx="11" cy="11" r="7"/><path d="M20 20l-4-4"/></svg><input id="q" placeholder="${esc(t('search_ph'))}" autocomplete="off"><div class="suggest" id="sug"></div></div>
      <select id="lang" aria-label="language">${Object.entries(window.LANGS).map(([k, v]) => `<option value="${k}" ${k === S.lang ? 'selected' : ''}>${v}</option>`).join('')}</select>
      <button class="btn" id="theme" title="${esc(t('theme'))}">◐</button></header>
      <main id="main"></main>`;
    $('#lang').onchange = e => { S.lang = e.target.value; store.set('ac_lang', S.lang); shell(); route(); };
    $('#theme').onclick = () => { const r = document.documentElement, dark = r.dataset.theme ? r.dataset.theme === 'dark' : matchMedia('(prefers-color-scheme: dark)').matches; r.dataset.theme = dark ? 'light' : 'dark'; store.set('ac_theme', r.dataset.theme); route(); };
    setupSearch(); fitNav();
  }
  // 菜单一行放不下时（英文等较长的语言、窄窗口），把菜单移到第二行，不让后面的菜单被藏起来
  function fitNav() {
    const top = $('.top'), nav = $('#nav'); if (!top || !nav) return;
    top.classList.remove('navrow'); if (nav.scrollWidth > nav.clientWidth + 2) top.classList.add('navrow');
  }
  addEventListener('resize', () => fitNav());
  document.addEventListener('mousemove', ev => { const tg = ev.target; if (!tg.closest) return; const h = tg.closest('[data-help]'); if (h) C.tip(esc(h.dataset.help), ev); else if (!tg.closest('svg,canvas')) C.tip(''); });

  function setupSearch() {
    const q = $('#q'), sug = $('#sug'); let items = [], on = 0;
    const show = () => {
      const s = q.value.trim().toLowerCase(); items = [];
      if (s) {
        TISSUES().forEach(x => { if (x.name.toLowerCase().includes(s) || (window.TISSUE_ZH[x.name] || '').includes(q.value.trim())) items.push({ h: '#/t/' + x.slug, a: tn(x.name), b: t('nav_tissue') }); });
        if (S.genes) { let k = 0; for (const g of S.genes.genes) { if (g.toLowerCase().startsWith(s)) { items.push({ h: '#/g/' + g, a: g, b: t('nav_gene') }); if (++k >= 8) break; } } }
        [...new Set(allPapers().map(p => p.paper_id))].forEach(p => { if (String(p).toLowerCase().includes(s)) items.push({ h: '#/papers?p=' + encodeURIComponent(p), a: p, b: t('nav_papers') }); });
        if (/^[A-Za-z0-9.\-]{2,}$/.test(q.value.trim()) && !items.some(i => i.b === t('nav_gene'))) items.push({ h: '#/g/' + q.value.trim().toUpperCase(), a: q.value.trim().toUpperCase(), b: t('nav_gene') });
      }
      items = items.slice(0, 14); on = 0;
      sug.innerHTML = items.map((it, i) => `<div data-i="${i}" class="${i === on ? 'on' : ''}"><span>${esc(it.a)}</span><small>${esc(it.b)}</small></div>`).join('');
      sug.style.display = items.length ? 'block' : 'none';
    };
    q.addEventListener('focus', () => getGenes().then(show).catch(() => { }));
    q.addEventListener('input', show);
    q.addEventListener('keydown', e => {
      if (e.key === 'ArrowDown' || e.key === 'ArrowUp') { on = (on + (e.key === 'ArrowDown' ? 1 : -1) + items.length) % Math.max(items.length, 1); [...sug.children].forEach((d, i) => d.classList.toggle('on', i === on)); e.preventDefault(); }
      if (e.key === 'Enter' && items[on]) { location.hash = items[on].h; q.value = ''; sug.style.display = 'none'; q.blur(); }
      if (e.key === 'Escape') { sug.style.display = 'none'; q.blur(); }
    });
    sug.addEventListener('mousedown', e => { const d = e.target.closest('[data-i]'); if (d) { location.hash = items[+d.dataset.i].h; q.value = ''; sug.style.display = 'none'; } });
    q.addEventListener('blur', () => setTimeout(() => sug.style.display = 'none', 150));
  }

  // ---------- 路由 ----------
  async function route() {
    const h = location.hash || '#/', main = $('#main'), [path, qs] = h.slice(1).split('?'), params = new URLSearchParams(qs || '');
    const parts = path.split('/').filter(Boolean), k = parts[0] || '';
    const navk = { '': 'overview', t: 'tissue', g: 'gene', papers: 'papers', bench: 'bench', compare: 'compare', analyze: 'analyze', about: 'about' }[k] || 'overview';
    document.querySelectorAll('#nav a').forEach(a => a.classList.toggle('on', a.dataset.k === navk));
    clearInterval(S.poll); C.tip(''); main.scrollTop = 0; figN = 0; tabN = 0; main.innerHTML = `<div class="loading">${esc(t('loading'))}</div>`;
    try {
      if (k === 'analyze') { await pageAnalyze(main); return; }
      if (k === 'papers') await loadServerPapers();
      if (k === 't') await pageTissue(main, parts[1] ? decodeURIComponent(parts[1]) : null);
      else if (k === 'g') await pageGene(main, parts[1] ? decodeURIComponent(parts[1]) : null);
      else if (k === 'papers') pagePapers(main, params.get('p'));
      else if (k === 'bench') pageBench(main);
      else if (k === 'compare') await pageCompare(main, params);
      else if (k === 'about') pageAbout(main);
      else pageOverview(main);
    } catch (e) { main.innerHTML = `<div class="empty">${esc(e.message)}</div>`; console.error(e); }
  }
  const DL_ICON = '<svg width="13" height="13" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M12 4v11M7 10l5 5 5-5M5 20h14"/></svg>';
  const exportBtns = (id, name) => `<span class="q" style="margin-left:auto"><button class="btn sm" data-png="${id}" data-name="${esc(name)}">${DL_ICON}${esc(t('export_png'))}</button></span>`;
  document.addEventListener('click', e => { const b = e.target.closest('[data-png]'); if (b) C.exportImage(document.getElementById(b.dataset.png), b.dataset.name); });

  // ---------- 总览 ----------
  function pageOverview(main) {
    const T = TISSUES(), sort = store.get('ac_sort') || 'name', only = store.get('ac_only') === '1';
    const nb = (S.index.benchmarks || []).length, np = new Set(allPapers().map(p => p.paper_id)).size;
    main.innerHTML = `<h1>${esc(t('ov_title'))}</h1><p class="meta">GTEx v10 · ${esc(S.index.built)}</p><p class="sub">${esc(t('ov_sub'))}</p>
      <div class="grid g4" style="margin-bottom:16px">
        <div class="kpi"><div class="l">${esc(t('k_tissues'))}</div><div class="v">${T.length}</div></div>
        <div class="kpi"><div class="l">${esc(t('k_donors'))}</div><div class="v">${nf(T.reduce((a, x) => a + x.n, 0))}</div></div>
        <div class="kpi"><div class="l">${esc(t('k_bench'))}</div><div class="v">${nb}</div><div class="d">${T.filter(x => x.n_bench).length} ${esc(t('k_tissues'))}</div></div>
        <div class="kpi"><div class="l">${esc(t('k_papers'))}</div><div class="v">${np}</div></div></div>
      <div class="card"><h2>${esc(t('ov_tab'))}<span class="q">${['ch_H3', 'ch_H1', 'ch_both', 'ch_none'].map((k, i) => `<span class="chip ${['c-good', 'c-bad', 'c-warn', 'c-neu'][i]}" style="margin-left:10px">${esc(t(k))}</span>`).join('')}</span></h2>
      <div class="toolbar"><label>${esc(t('sort_by'))}</label><select id="sort">${[['name', 's_name'], ['rho', 's_rho'], ['sim', 's_sim'], ['drop', 's_drop']].map(([v, k]) => `<option value="${v}" ${v === sort ? 'selected' : ''}>${esc(t(k))}</option>`).join('')}</select>
        <label style="display:flex;gap:6px;align-items:center;color:var(--ink2);font-size:15.5px"><input type="checkbox" id="only" ${only ? 'checked' : ''}>${esc(t('only_bench'))}</label>
</div>
      <div class="tablebox"><table class="t" id="ovtab"></table></div><p class="tnote">${esc(t('ov_tab_note'))}</p></div>
      <div class="card" style="margin-top:16px"><h2>${esc(t('map_scatter'))} ${exportBtns('ovsc', 'overview_map')}</h2><figure class="fig"><div id="ovsc"></div>${figcap(t('ov_fig'), t('ov_fig_note'))}</figure></div>`;
    $('#sort').onchange = e => { store.set('ac_sort', e.target.value); pageOverview(main); };
    $('#only').onchange = e => { store.set('ac_only', e.target.checked ? '1' : '0'); pageOverview(main); };
    const key = { name: x => tn(x.name), rho: x => -x.rho, sim: x => x.similarity, drop: x => -(1 - x.sig_H3 / Math.max(x.sig_H1, 1)) }[sort];
    const L = T.filter(x => !only || x.n_bench).slice().sort((a, b) => { const A = key(a), B = key(b); return typeof A === 'string' ? A.localeCompare(B, S.lang) : A - B; });
    $('#ovtab').innerHTML = `<thead><tr><th>${esc(t('col_tissue'))}</th><th class="n">n</th><th class="n">ρ</th><th class="n">${esc(t('k_vent'))}</th><th class="n">${esc(t('k_sim'))}</th><th class="n">${esc(t('lbl_sig'))} H1 → H3</th><th class="n">${esc(t('k_flip'))}</th><th class="n">${esc(t('nav_bench'))}</th><th>${esc(t('col_verdict'))}</th></tr></thead><tbody>
      ${L.map(x => { const j = judge(x); return `<tr class="click" data-h="#/t/${x.slug}"><td>${esc(tn(x.name))}${zh() ? `<div class="muted" style="font-size:14px">${esc(x.name)}</div>` : ''}</td><td class="n">${x.n}</td><td class="n">${sg(x.rho)}</td>
        <td class="n">${pct(x.vent_young)} / ${pct(x.vent_old)}</td><td class="n">${f2(x.similarity)}</td><td class="n">${nf(x.sig_H1)} → ${nf(x.sig_H3)}</td><td class="n">${nf(x.flipped)}</td><td class="n">${x.n_bench || '—'}</td><td>${chipFor(j)}</td></tr>`; }).join('')}</tbody>`;
    $('#ovtab').onclick = e => { const d = e.target.closest('[data-h]'); if (d) location.hash = d.dataset.h; };
    const col = { good: C.css('--good'), bad: C.css('--bad'), neu: C.css('--warn'), none: C.css('--muted') };
    const js = T.map(judge);
    C.scatter($('#ovsc'), {
      x: T.map(x => x.rho), y: T.map(x => x.similarity), size: 5.5, height: 380, xlab: t('x_rho'), ylab: t('y_sim'),
      pointColor: i => col[js[i].cls], label: i => `<b>${esc(tn(T[i].name))}</b><br>ρ ${sg(T[i].rho)} · ${esc(t('k_sim'))} ${f2(T[i].similarity)}<br>${esc(t(js[i].chip))}`,
      onClick: i => location.hash = '#/t/' + T[i].slug
    });
  }

  // ---------- 组织 ----------
  async function pageTissue(main, slug) {
    if (!slug) {
      main.innerHTML = `<h1>${esc(t('nav_tissue'))}</h1><p class="meta">GTEx v10 · ${esc(t('n_tissues', { n: TISSUES().length }))}</p><div class="tiles">${TISSUES().slice().sort((a, b) => tn(a.name).localeCompare(tn(b.name), S.lang)).map(x => `<div class="tile" onclick="location.hash='#/t/${x.slug}'"><span class="nm">${esc(tn(x.name))}</span><span class="tn">n = ${x.n}　${chipFor(judge(x))}</span></div>`).join('')}</div>`; return;
    }
    const J = await getTissue(slug), j = judge(J), D = DCOL();
    const vcls = { good: 'good', bad: 'bad', neu: 'neu', none: 'neu' }[j.cls];
    const warns = [...J.warnings, ...J.rec_warnings.filter(w => !w.includes('可靠程度低'))].map(w => `<div class="warnline">${esc(warnText(w, J))}</div>`).join('');
    main.innerHTML = `<div style="display:flex;align-items:flex-start;gap:12px;flex-wrap:wrap"><div><h1>${esc(tn(J.name))}</h1><p class="meta">${zh() ? esc(J.name) + ' · ' : ''}GTEx v10 · n = ${J.n} · ${esc(t('nav_bench'))} ${J.benchmarks.length}</p></div>
      <div style="margin-left:auto;display:flex;gap:8px"><a class="btn" href="#/compare?a=${J.slug}">${esc(t('nav_compare'))}</a></div></div>
      <div class="verdict ${vcls}"><div><div class="big">${esc(t(j.chip))}</div><p>${esc(j.text)}</p>${S.lang === 'zh-CN' && J.reasons.length ? `<p style="font-size:14.5px">${J.reasons.map(esc).join('<br>')}</p>` : ''}</div></div>
      ${warns}
      <div class="grid g4" style="margin:16px 0">
        <div class="kpi"><div class="l">${esc(t('k_vent'))}</div><div class="v">${pct(J.vent_young)} / ${pct(J.vent_old)}</div><div class="d">ρ ${sg(J.rho)} ${help('h_rho')}</div></div>
        <div class="kpi"><div class="l">${esc(t('k_sim'))} ${help('h_sim')}</div><div class="v">${f2(J.similarity)}</div></div>
        <div class="kpi"><div class="l">${esc(t('k_sig'))}</div><div class="v">${nf(J.sig_H1)} → ${nf(J.sig_H3)}</div></div>
        <div class="kpi"><div class="l">${esc(t('k_flip'))}</div><div class="v">${nf(J.flipped)}</div></div></div>
      <div class="grid g2">
        <div class="card"><h2>${esc(t('ti_age_death'))} ${exportBtns('agebar', J.slug + '_age_death')}</h2><figure class="fig"><div id="agebar"></div>
          <div class="legend">${[0, 1, 2, 3, 4].map(k => `<span><i style="background:${D[k]}"></i>${k} ${esc(t('d' + k))}</span>`).join('')}</div>${figcap(t('t_fig1'), t('h_rho'))}</figure></div>
        <div class="card"><h2>${esc(t('ti_forest'))} ${exportBtns('forest', J.slug + '_living')}</h2><figure class="fig"><div id="forest"></div>${figcap(t('t_fig2'), t('t_fig2_note'))}</figure></div></div>
      <div class="card" style="margin-top:18px"><h2>${esc(t('ti_scatter'))} ${exportBtns('sc', J.slug + '_H1_vs_H3')}</h2><figure class="fig"><div id="sc"></div>
        <div class="legend"><span><i style="background:${C.css('--flip')}"></i>${esc(t('flipped'))} (${nf(J.flipped)})</span><span><i style="background:${C.css('--line2')}"></i>${esc(t('others'))}</span></div>${figcap(t('t_fig3'), t('t_fig3_note'))}</figure></div>
      <div class="card" style="margin-top:18px"><h2>${esc(t('ti_forest'))} · H1 … H6</h2>${tabcap(t('t_tab2'))}<div id="hl"></div></div>
      <div class="card" style="margin-top:18px"><h2>${esc(t('ti_genes'))}</h2>${tabcap(t('t_tab1'))}<div id="gt"></div></div>`;
    C.stacked($('#agebar'), J.by_age.map(r => ({ label: r.decade + '–' + (r.decade + 9), values: [0, 1, 2, 3, 4].map(k => r[k]) })), D, { percent: true, names: [0, 1, 2, 3, 4].map(k => k + ' ' + t('d' + k)) });
    // 森林图：每个基准一组，H2–H6 相对 H1 的提高
    if (!J.conc.length) $('#forest').innerHTML = `<div class="empty">${esc(t('no_bench'))}</div>`;
    else {
      const rows = []; const lc = { '改善': C.css('--good'), '变差': C.css('--bad') };
      J.benchmarks.forEach((b, bi) => {
        const cs = J.conc.filter(c => c.benchmark === b.id), h1 = cs.find(c => c.handling === 'H1');
        rows.push({ label: `${benchLabel(b)} · ${rel(b.reliability)}`, bold: true, sep: bi > 0, right: h1 ? `${S.lang === 'en' ? 'H1' : 'M1'} ${sg(h1.M1)}` : '' });
        cs.filter(c => c.handling !== 'H1').forEach(c => rows.push({
          label: '   ' + c.handling + ' ' + t(c.handling), est: c.dM1, lo: c.lo95, hi: c.hi95, color: lc[c.label] || C.css('--muted'), right: lab(c.label),
          tip: `<b>${esc(c.handling)} ${esc(t(c.handling))}</b><br>${S.lang === 'en' ? 'Concordance' : 'M1'} ${sg(c.M1, 3)} · ${S.lang === 'en' ? 'change' : 'ΔM1'} ${sg(c.dM1, 3)} (${sg(c.lo95)}, ${sg(c.hi95)})<br>${esc(t('agree'))} ${pct(c.agree)}<br>${nf(c.n_genes)} genes`
        }));
      });
      C.forest($('#forest'), rows, { ref: 0, xlab: S.lang === 'en' ? 'Change in concordance vs H1' : 'ΔM1 vs H1', labelWidth: 230 });
    }
    // 散点
    const g = J.genes, h1 = J.t.H1, h3 = J.t.H3, fl = J.flip, cA = C.css('--flip'), cB = C.css('--line2');
    C.scatter($('#sc'), {
      x: h1, y: h3, cls: fl, colors: [cB, cA], xlab: t('x_H1'), ylab: t('y_H3'), zero: true, diag: true,
      label: i => `<b>${esc(g[i])}</b><br>H1 t ${sg(h1[i])} · H3 t ${sg(h3[i])}${fl[i] ? '<br>⇄ ' + esc(t('flipped')) : ''}`,
      onClick: i => location.hash = '#/g/' + g[i]
    });
    geneTable($('#gt'), J);
    // 六种做法汇总表
    const hs = ['H1', 'H2', 'H3', 'H4', 'H5', 'H6'];
    $('#hl').innerHTML = `<div style="overflow:auto"><table class="t"><tr><th></th>${hs.map(h => `<th class="n">${h}<br><span class="muted" style="font-weight:400">${esc(t(h))}</span></th>`).join('')}</tr>
      ${J.benchmarks.map(b => `<tr><td>${esc(benchLabel(b))} <span class="chip ${relCls(b.reliability)}">${esc(rel(b.reliability))}</span></td>${hs.map(h => { const c = J.conc.find(c => c.benchmark === b.id && c.handling === h); return `<td class="n">${c ? sg(c.M1) + (c.label ? `<br><span class="chip ${labCls(c.label)}">${esc(lab(c.label))}</span>` : '') : '—'}</td>`; }).join('')}</tr>`).join('') || `<tr><td colspan="7" class="muted">${esc(t('no_bench'))}</td></tr>`}</table></div>`;
  }

  function geneTable(box, J) {
    const bids = Object.keys(J.bench_z || {}), N = J.genes.length;
    const st = { q: '', flip: false, sort: 'H3abs', dir: -1, page: 0 };
    const val = (i, c) => c === 'gene' ? J.genes[i] : c === 'H1' ? J.t.H1[i] : c === 'H3' ? J.t.H3[i] : c === 'H3abs' ? Math.abs(J.t.H3[i] ?? 0) : c === 'q1' ? J.q.H1[i] : c === 'q3' ? J.q.H3[i] : c === 'flip' ? J.flip[i] : J.bench_z[c][i];
    const draw = () => {
      let idx = [...Array(N).keys()]; const q = st.q.toUpperCase();
      if (q) idx = idx.filter(i => J.genes[i].toUpperCase().includes(q)); if (st.flip) idx = idx.filter(i => J.flip[i]);
      idx.sort((a, b) => { const A = val(a, st.sort), B = val(b, st.sort); if (A == null) return 1; if (B == null) return -1; return (A < B ? -1 : A > B ? 1 : 0) * st.dir; });
      const P = 50, pages = Math.max(1, Math.ceil(idx.length / P)); st.page = Math.min(st.page, pages - 1);
      const cols = [['gene', t('col_gene')], ['H1', t('col_h1')], ['H3', t('col_h3')], ['q1', t('col_q1')], ['q3', t('col_q3')], ['flip', t('col_flip')], ...bids.map(b => [b, t('col_bench') + ' · ' + b])];
      box.querySelector('tbody, table') && 0;
      box.innerHTML = `<div class="toolbar"><input id="gtq" placeholder="${esc(t('col_gene'))}…" value="${esc(st.q)}" style="height:30px;border:1px solid var(--line2);border-radius:8px;padding:0 10px;background:var(--panel2);color:var(--ink)">
        <label style="display:flex;gap:6px;align-items:center;font-size:15.5px;color:var(--ink2)"><input type="checkbox" id="gtf" ${st.flip ? 'checked' : ''}>${esc(t('only_flipped'))}</label><span style="flex:1"></span>
        <button class="btn sm" id="gtx">⤓ ${esc(t('export_csv'))}</button></div>
        <div style="overflow:auto"><table class="t"><thead><tr>${cols.map(([k, l]) => `<th data-s="${k}" class="${k === 'gene' ? '' : 'n'}">${esc(l)}${st.sort === k || (k === 'H3' && st.sort === 'H3abs') ? (st.dir > 0 ? ' ▲' : ' ▼') : ''}</th>`).join('')}</tr></thead><tbody>
        ${idx.slice(st.page * P, st.page * P + P).map(i => `<tr><td class="mono"><a href="#/g/${esc(J.genes[i])}">${esc(J.genes[i])}</a></td><td class="n ${J.t.H1[i] > 0 ? 'pos' : 'neg'}">${sg(J.t.H1[i])}</td><td class="n ${J.t.H3[i] > 0 ? 'pos' : 'neg'}">${sg(J.t.H3[i])}</td>
          <td class="n">${J.q.H1[i] == null ? '—' : J.q.H1[i] < 1e-4 ? '<1e-4' : f2(J.q.H1[i], 4)}</td><td class="n">${J.q.H3[i] == null ? '—' : J.q.H3[i] < 1e-4 ? '<1e-4' : f2(J.q.H3[i], 4)}</td><td class="n">${J.flip[i] ? '<span class="chip c-acc">⇄</span>' : ''}</td>
          ${bids.map(b => `<td class="n ${J.bench_z[b][i] > 0 ? 'pos' : 'neg'}">${sg(J.bench_z[b][i])}</td>`).join('')}</tr>`).join('')}</tbody></table></div>
        <div class="pager"><span>${esc(t('page_of', { a: st.page + 1, b: pages, n: nf(idx.length) }))}</span><button class="btn sm" id="pp" ${st.page ? '' : 'disabled'}>‹</button><button class="btn sm" id="pn" ${st.page < pages - 1 ? '' : 'disabled'}>›</button></div>`;
      const qi = box.querySelector('#gtq'); qi.oninput = () => { st.q = qi.value; st.page = 0; draw(); const n = box.querySelector('#gtq'); n.focus(); n.setSelectionRange(n.value.length, n.value.length); };
      box.querySelector('#gtf').onchange = e => { st.flip = e.target.checked; st.page = 0; draw(); };
      box.querySelector('#pp').onclick = () => { st.page--; draw(); }; box.querySelector('#pn').onclick = () => { st.page++; draw(); };
      box.querySelectorAll('th[data-s]').forEach(th => th.onclick = () => { const k = th.dataset.s; if (st.sort === k) st.dir *= -1; else { st.sort = k; st.dir = k === 'gene' ? 1 : -1; } draw(); });
      box.querySelector('#gtx').onclick = () => C.exportTSV(idx.map(i => Object.fromEntries([['gene', J.genes[i]], ['t_H1', J.t.H1[i]], ['t_H3', J.t.H3[i]], ['q_H1', J.q.H1[i]], ['q_H3', J.q.H3[i]], ['flipped_by_H3', J.flip[i]], ...bids.map(b => ['living_z_' + b, J.bench_z[b][i]])])),
        ['gene', 't_H1', 't_H3', 'q_H1', 'q_H3', 'flipped_by_H3', ...bids.map(b => 'living_z_' + b)], J.slug + '_genes');
    };
    draw();
  }

  // ---------- 基因 ----------
  async function pageGene(main, gene) {
    main.innerHTML = `<h1>${esc(t('gene_title'))}</h1><div class="toolbar"><input id="gin" placeholder="${esc(t('gene_ph'))}" value="${esc(gene || '')}" style="height:36px;width:280px;border:1px solid var(--line2);border-radius:8px;padding:0 12px;background:var(--panel);color:var(--ink);font-family:var(--mono)"><button class="btn primary" id="go">→</button></div><div id="gbody"><div class="loading">${esc(t('loading'))}</div></div>`;
    const go = () => { const v = $('#gin').value.trim(); if (v) location.hash = '#/g/' + v.toUpperCase(); };
    $('#go').onclick = go; $('#gin').onkeydown = e => { if (e.key === 'Enter') go(); };
    const G = await getGenes(), body = $('#gbody');
    if (!gene) { body.innerHTML = `<div class="card"><p class="muted">${esc(t('gene_ph'))}</p><div class="genechips">${['CDKN2A', 'CDKN1A', 'B2M', 'C4A', 'EDA2R', 'LMNA', 'IGF1', 'COL1A1', 'MT-CO1', 'HBB'].filter(g => G.gi.has(g)).map(g => `<a href="#/g/${g}">${g}</a>`).join('')}</div></div>`; return; }
    let gi = G.gi.get(gene); if (gi == null) { const alt = G.genes.find(x => x.toUpperCase() === gene.toUpperCase()); if (alt) gi = G.gi.get(alt); }
    if (gi == null) { body.innerHTML = `<div class="empty">${esc(t('no_gene'))}</div>`; return; }
    gene = G.genes[gi];
    const bm = S.index.benchmarks || [];
    const rows = G.tissues.map((s, j) => {
      const T = tBySlug(s); if (!T || G.H3[gi][j] == null) return null;
      const zs = bm.filter(b => String(b.gtex_tissue).split(';').includes(T.name)).map(b => ({ id: b.id, z: (G.bench_z[b.id] || [])[gi], rel: b.reliability })).filter(x => x.z != null);
      return { slug: s, name: T.name, a: G.H1[gi][j], b: G.H3[gi][j], flip: G.flip[gi][j], zs, z: zs.length ? zs[0].z : null };
    }).filter(Boolean).sort((p, q) => (q.b ?? 0) - (p.b ?? 0));
    const nflip = rows.filter(r => r.flip).length, nz = rows.filter(r => r.zs.length);
    body.innerHTML = `<div style="display:flex;gap:10px;align-items:baseline;flex-wrap:wrap;margin-bottom:12px"><h2 class="mono" style="font-size:29px;margin:0">${esc(gene)}</h2>
        <span class="chip c-neu">${rows.length} ${esc(t('k_tissues'))}</span>${nflip ? `<span class="chip c-acc">⇄ ${esc(t('flips_in', { k: nflip }))}</span>` : ''}
        <a class="btn sm" style="margin-left:auto" target="_blank" rel="noopener" href="https://www.genecards.org/cgi-bin/carddisp.pl?gene=${encodeURIComponent(gene)}">GeneCards ↗</a>
        <a class="btn sm" target="_blank" rel="noopener" href="https://gtexportal.org/home/gene/${encodeURIComponent(gene)}">GTEx Portal ↗</a></div>
      <div class="card"><h2>${esc(t('dumbbell'))} ${exportBtns('db', gene + '_tissues')}</h2><div id="db"></div>
        <div class="legend"><span><i style="background:${C.css('--muted')};border-radius:50%"></i>${esc(t('H1'))}</span><span><i style="background:${C.css('--bad')};border-radius:50%"></i>${esc(t('H3'))} &gt; 0</span><span><i style="background:${C.css('--blue')};border-radius:50%"></i>${esc(t('H3'))} &lt; 0</span><span>▲▼ ${esc(t('living'))}</span><span style="color:var(--accent)">⇄ ${esc(t('flipped'))}</span></div></div>
      ${nz.length ? `<div class="card" style="margin-top:14px"><h2>${esc(t('living'))}</h2><table class="t"><tr><th>${esc(t('col_tissue'))}</th><th class="n">${esc(t('col_h1'))}</th><th class="n">${esc(t('col_h3'))}</th><th>${esc(t('nav_bench'))}</th><th class="n">${esc(t('col_bench'))}</th></tr>
        ${nz.flatMap(r => r.zs.map((z, k) => `<tr><td>${k ? '' : `<a href="#/t/${r.slug}">${esc(tn(r.name))}</a>`}</td><td class="n ${r.a > 0 ? 'pos' : 'neg'}">${k ? '' : sg(r.a)}</td><td class="n ${r.b > 0 ? 'pos' : 'neg'}">${k ? '' : sg(r.b)}</td><td>${esc(z.id)} <span class="chip ${relCls(z.rel)}">${esc(rel(z.rel))}</span></td><td class="n ${z.z > 0 ? 'pos' : 'neg'}">${sg(z.z)}</td></tr>`)).join('')}</table></div>` : ''}
      <div class="card" style="margin-top:14px"><h2>${esc(t('expr_title'))}</h2><div class="toolbar"><select id="exT">${rows.slice().sort((p, q) => tn(p.name).localeCompare(tn(q.name), S.lang)).map(r => `<option value="${esc(r.name)}">${esc(tn(r.name))}</option>`).join('')}</select><button class="btn" id="exGo">${esc(t('expr_load'))}</button></div>
        <div id="ex"></div><p class="muted" style="font-size:14.5px">${esc(t('expr_note'))}</p></div>`;
    C.dumbbell($('#db'), rows.map(r => ({
      label: tn(r.name), a: r.a, b: r.b, flip: r.flip, z: r.z, onClick: () => location.hash = '#/t/' + r.slug,
      tip: `<b>${esc(tn(r.name))}</b><br>H1 t ${sg(r.a)} → H3 t ${sg(r.b)}${r.flip ? '<br>⇄ ' + esc(t('flipped')) : ''}${r.zs.map(z => `<br>${esc(z.id)}: z ${sg(z.z)}`).join('')}`
    })), { xlab: 't' });
    $('#exGo').onclick = () => drawExpr($('#ex'), $('#exT').value, gene);
  }

  async function drawExpr(box, tissue, gene) {
    box.innerHTML = `<div class="loading">${esc(t('loading'))}</div>`;
    let d; try { d = await fetchJSON(`api/expr?tissue=${encodeURIComponent(tissue)}&gene=${encodeURIComponent(gene)}`); } catch (e) { box.innerHTML = `<div class="empty">${esc(t('expr_need'))}</div>`; return; }
    if (d.error === 'need_download') return askDownload(box, d, () => drawExpr(box, tissue, gene));
    if (d.error) { box.innerHTML = `<div class="empty">${esc(d.error)}</div>`; return; }
    const D = DCOL(), lines = [];
    const fit = idx => { const n = idx.length; if (n < 5) return null; let mx = 0, my = 0; idx.forEach(i => { mx += d.age[i]; my += d.expr[i]; }); mx /= n; my /= n; let sxy = 0, sxx = 0; idx.forEach(i => { sxy += (d.age[i] - mx) * (d.expr[i] - my); sxx += (d.age[i] - mx) ** 2; }); const b = sxx ? sxy / sxx : 0; const xs = idx.map(i => d.age[i]); return { x0: Math.min(...xs), x1: Math.max(...xs), y0: my + b * (Math.min(...xs) - mx), y1: my + b * (Math.max(...xs) - mx) }; };
    [0, 1, 2, 3, 4].forEach(k => { const f = fit(d.age.map((_, i) => i).filter(i => d.hardy[i] === k)); if (f && d.hardy.filter(h => h === k).length >= 15) lines.push({ ...f, color: D[k] }); });
    const all = fit(d.age.map((_, i) => i)); if (all) lines.push({ ...all, color: C.css('--ink'), dash: true });
    box.innerHTML = `<div id="exsc"></div><div class="legend">${[0, 1, 2, 3, 4].map(k => `<span><i style="background:${D[k]}"></i>${k} ${esc(t('d' + k))} (${d.hardy.filter(h => h === k).length})</span>`).join('')}<span style="margin-left:auto">${exportBtns('exsc', gene + '_' + tissue.replace(/\W+/g, '_'))}</span></div>`;
    C.scatter($('#exsc'), { x: d.age, y: d.expr, size: 3, height: 380, xlab: 'Age', ylab: `${gene} log2 CPM`, pointColor: i => D[d.hardy[i]] || C.css('--muted'), lines, label: i => `${esc(t('d' + d.hardy[i]))}<br>${d.age[i]} y · ${f2(d.expr[i])}` });
  }

  // ---------- 按需从 GTEx 官方下载（本机没有的组织）----------
  const MB = b => (b / 1048576).toFixed(1);
  const fsize = b => b < 1e5 ? Math.max(1, Math.round(b / 1024)) + ' KB' : MB(b) + ' MB';
  const parentDir = p => String(p || '').replace(/[\\/][^\\/]*$/, '');
  const dlName = r => r.kind === 'meta' ? t(/Subject/.test(r.file) ? 'dl_meta_subj' : 'dl_meta_samp') : t('dl_counts_of', { t: tn(r.tissue) });
  const saveTo = (cd, md, withMeta) => !withMeta ? cd : parentDir(cd) === parentDir(md) ? parentDir(cd) : cd + ' · ' + md;
  // 基因页：列出要下载的文件和大小，用户点了才下
  function askDownload(box, d, again) {
    const tot = d.files.reduce((a, f) => a + f.bytes, 0);
    box.innerHTML = `<div class="dlbox"><p style="margin:0 0 6px">${esc(t('dl_need'))}</p>
      <ul style="margin:0 0 6px;padding-left:20px">${d.files.map(f => `<li>${esc(dlName(f))} · ${fsize(f.bytes)} <span class="muted mono" style="font-size:13px">${esc(f.file)}</span></li>`).join('')}</ul>
      <p class="muted" style="font-size:14.5px;margin:0">${esc(t('dl_to', { p: saveTo(d.counts_dir, d.meta_dir, d.files.some(f => f.kind === 'meta')) }))}<br>${esc(t('dl_src', { s: d.source }))}</p>
      <div class="toolbar" style="margin-top:10px"><button class="btn primary" data-dl>⤓ ${esc(t('dl_go', { mb: MB(tot) }))}</button></div><div class="dlprog"></div></div>`;
    const b = box.querySelector('[data-dl]'), pr = box.querySelector('.dlprog');
    b.onclick = async () => {
      b.disabled = true;
      try { await postJSON('api/gtex/fetch', { tissues: [d.tissue] }); } catch (e) { b.disabled = false; pr.innerHTML = `<div class="warnline">${esc(t('dl_fail', { e: e.message }))}</div>`; return; }
      dlWatch(pr, d.files, again, () => b.disabled = false);
    };
  }
  // 轮询下载进度；这些文件都下完就调用 onDone；有失败的列出手动下载地址并调用 onFail
  function dlWatch(el, rows, onDone, onFail) {
    const mine = rows.map(r => r.file);
    const tick = async () => {
      if (!el.isConnected) return;   // 已离开本页（下载在后台继续）
      let s; try { s = await fetchJSON('api/gtex/progress'); } catch (e) { setTimeout(tick, 1500); return; }
      const err = mine.filter(f => s.errors[f]), pending = mine.filter(f => !s.done.includes(f) && !s.errors[f]);
      if (pending.length && s.active) {
        const c = s.current, left = pending.length - (c && mine.includes(c.file) ? 1 : 0);
        el.innerHTML = c ? `<div class="pbar"><i style="width:${(c.done / c.bytes * 100).toFixed(1)}%"></i></div>
          <div class="toolbar"><span class="muted" style="font-size:14.5px">${esc(t('dl_progress', { f: dlName(c), a: MB(c.done), b: MB(c.bytes) }))}${left > 0 ? ' · ' + esc(t('dl_left', { n: left })) : ''}</span><button class="btn sm" data-cancel>${esc(t('dl_cancel'))}</button></div>`
          : `<div class="muted" style="font-size:14.5px"><span class="spin"></span>${esc(t('dl_wait'))}</div>`;
        const cb = el.querySelector('[data-cancel]'); if (cb) cb.onclick = () => postJSON('api/gtex/cancel', {}).catch(() => { });
        setTimeout(tick, 800); return;
      }
      if (err.length) {
        el.innerHTML = `<div class="warnline">${esc(t('dl_fail', { e: err.map(f => f + '：' + s.errors[f]).join('；') }))}</div>
          <p class="muted" style="font-size:14.5px;margin:8px 0 4px">${esc(t('dl_manual'))}</p><div class="code">${rows.filter(r => !s.done.includes(r.file)).map(r => esc(r.url) + '\n  → ' + esc(r.dir)).join('\n')}</div>`;
        if (onFail) onFail(); return;
      }
      el.innerHTML = ''; onDone(s);
    };
    tick();
  }

  // ---------- 文献复查 ----------
  const allPapers =() => (S.index.papers || []).concat(S.serverPapers || [], S.papers);
  async function loadServerPapers() { try { S.serverPapers = await fetchJSON('api/papers'); } catch (e) { S.serverPapers = []; } }
  function pvBase(p) { return p.baseline == null || p.baseline === '' || !Number.isFinite(+p.baseline) ? NaN : +p.baseline; }
  // 与随机基线比较（core.flip_baseline）：能翻转的基因里活人方向常本来就与名单相反，随机水平一般不是 50%
  function pvJudge(p) { if (p.lo95 == null || p.lo95 === '' || !Number.isFinite(+p.lo95)) return ['pv_unc', 'c-neu']; const b = pvBase(p); if (!Number.isFinite(b)) return ['pv_nobase', 'c-neu']; return +p.lo95 > b ? ['pv_good', 'c-good'] : +p.hi95 < b ? ['pv_bad', 'c-bad'] : ['pv_unc', 'c-neu']; }
  function pagePapers(main, focus) {
    const P = allPapers();
    main.innerHTML = `<h1>${esc(t('papers_title'))}</h1><p class="sub">${esc(t('papers_sub'))}</p>
      <div class="toolbar"><label class="btn" style="cursor:pointer">⤒ ${esc(t('import_batch'))}<input type="file" id="pf" accept=".tsv,.txt,.csv" multiple hidden></label><span id="pmsg" class="muted"></span><span style="flex:1"></span><button class="btn sm" id="pex">⤓ ${esc(t('export_csv'))}</button></div>
      ${P.length ? `<div class="card"><h2>${esc(t('forest_papers'))} ${exportBtns('pfo', 'papers_forest')}</h2><div id="pfo"></div><p class="muted" style="font-size:14.5px">${esc(t('ref50'))}</p></div>
      <div class="card" style="margin-top:14px"><div style="overflow:auto"><table class="t"><tr><th>${esc(t('col_paper'))}</th><th>${esc(t('col_tissue'))}</th><th class="n">${esc(t('col_matched'))}</th><th class="n">${esc(t('col_flipped'))}</th><th class="n">${esc(t('col_frac'))}</th><th class="n">${esc(t('col_list_living'))}</th><th class="n">${esc(t('col_living'))}</th><th>${esc(t('col_verdict'))}</th></tr>
      ${P.map((p, i) => { const [k, c] = pvJudge(p), T = TISSUES().find(x => x.name === p.gtex_tissue); return `<tr data-i="${i}" style="cursor:pointer" class="${focus && p.paper_id === focus ? 'focus' : ''}"><td><b>${esc(p.paper_id)}</b>${p.list_source && p.list_source !== 'published' ? `<div class="muted" style="font-size:14px">${esc(t('ls_' + p.list_source))}</div>` : ''}</td><td>${T ? `<a href="#/t/${T.slug}">${esc(tn(p.gtex_tissue))}</a>` : esc(tn(p.gtex_tissue))}</td><td class="n">${nf(p.n_matched)}</td><td class="n">${nf(p.n_flipped)}</td><td class="n">${pct(p.frac_flipped)}</td><td class="n">${p.list_agree == null || p.list_agree === '' ? '—' : `${pct(p.list_agree)} <span class="muted">(${pct(p.list_lo95)}–${pct(p.list_hi95)}) · ${esc(t('chance'))} ${pct(p.list_chance)}</span>`}</td><td class="n">${p.p_bench_sides_H3 == null ? '—' : `${pct(p.p_bench_sides_H3)} <span class="muted">(${pct(p.lo95)}–${pct(p.hi95)})${Number.isFinite(pvBase(p)) ? ` · ${esc(t('chance'))} ${pct(pvBase(p))}` : ''}</span>`}</td><td><span class="chip ${c}">${esc(t(k))}</span></td></tr>
        <tr id="pd${i}" style="display:${focus && p.paper_id === focus ? 'table-row' : 'none'}"><td colspan="7"><div class="muted" style="font-size:14.5px;margin-bottom:6px">${esc(t('flipped_genes'))} (${nf((p.flipped_genes || []).length)})</div><div class="genechips">${(p.flipped_genes || []).slice(0, 400).map(g => `<a href="#/g/${esc(g)}">${esc(g)}</a>`).join('') || '—'}</div></td></tr>`; }).join('')}</table></div></div>` : `<div class="empty">${esc(t('none'))}</div>`}`;
    if (P.length) {
      const rows = P.map(p => ({ label: `${p.paper_id} · ${tn(p.gtex_tissue)}`, est: p.p_bench_sides_H3, lo: p.lo95, hi: p.hi95, ref: pvBase(p), square: true, color: C.css(pvJudge(p)[1] === 'c-good' ? '--good' : pvJudge(p)[1] === 'c-bad' ? '--bad' : '--muted'), right: p.n_flipped_with_bench != null ? 'n=' + p.n_flipped_with_bench : '', tip: `<b>${esc(p.paper_id)}</b> · ${esc(tn(p.gtex_tissue))}<br>${esc(t(pvJudge(p)[0]))}` }));
      C.forest($('#pfo'), rows, { xr: [0, 1], pct: true, labelWidth: 260 });
      document.querySelectorAll('tr[data-i]').forEach(tr => tr.onclick = e => { if (e.target.closest('a')) return; const d = $('#pd' + tr.dataset.i); d.style.display = d.style.display === 'none' ? 'table-row' : 'none'; });
    }
    $('#pex').onclick = () => C.exportTSV(P, ['paper_id', 'gtex_tissue', 'n_published', 'n_matched', 'n_flipped', 'frac_flipped', 'benchmark', 'n_list_with_bench', 'list_agree', 'list_lo95', 'list_hi95', 'list_chance', 'n_flipped_with_bench', 'p_bench_sides_H3', 'lo95', 'hi95', 'baseline', 'verdict'], 'papers_recheck');
    $('#pf').onchange = async e => {
      let n = 0;
      for (const f of e.target.files) {
        const txt = (await f.text()).replace(/^﻿/, ''), lines = txt.split(/\r?\n/).filter(Boolean), sep = lines[0].includes('\t') ? '\t' : ',', head = lines[0].split(sep);
        lines.slice(1).forEach(l => { const v = l.split(sep), r = {}; head.forEach((h, i) => { const x = v[i]; r[h] = x === '' || x == null ? null : isNaN(+x) ? x : +x; }); if (r.paper_id) { r.flipped_genes = []; S.papers.push(r); n++; } });
      }
      pagePapers(main); $('#pmsg').textContent = t('imported', { n });
    };
  }

  // ---------- 活人基准 ----------
  function pageBench(main) {
    const B = S.index.benchmarks || [], cons = S.index.consistency || [];
    main.innerHTML = `<h1>${esc(t('bench_title'))}</h1><p class="sub">${esc(t('bench_sub'))}</p>
      <div class="card"><div style="overflow:auto"><table class="t"><tr><th>ID</th>${zh() ? `<th>${esc(t('nav_bench'))}</th>` : ''}<th>${esc(t('col_tissue'))}</th><th class="n">n</th><th class="n">${esc(t('genes_n', { n: '' }))}</th><th>${esc(t('rel'))}</th><th>${esc(t('license'))}</th></tr>
      ${B.map(b => `<tr><td class="mono">${esc(b.id)}<br><span class="muted" style="font-size:13px">${esc(b.source || '')}</span></td>${zh() ? `<td>${esc(b.label)}<br><span class="muted" style="font-size:13px">${esc(b.population || '')}</span></td>` : ''}<td>${String(b.gtex_tissue).split(';').map(x => { const T = TISSUES().find(y => y.name === x); return T ? `<a href="#/t/${T.slug}">${esc(tn(x))}</a>` : esc(tn(x)); }).join('<br>')}</td>
        <td class="n">${nf(b.n)}</td><td class="n">${nf(b.n_genes)}</td><td><span class="chip ${relCls(b.reliability)}">${esc(rel(b.reliability))}</span>${zh() && b.note ? `<div class="muted" style="font-size:13px;max-width:260px">${esc(b.note)}</div>` : ''}</td><td style="font-size:14.5px;max-width:260px">${esc(String(b.license || '').split('；')[0])}</td></tr>`).join('')}</table></div></div>
      <div class="card" style="margin-top:14px"><h2>${esc(t('heat'))} ${exportBtns('hm', 'benchmark_consistency')}</h2><div id="hm"></div></div>`;
    const ids = [...new Set(cons.flatMap(c => [c.a, c.b]))].sort((a, b) => String(benchById(a).gtex_tissue).localeCompare(String(benchById(b).gtex_tissue)) || a.localeCompare(b));
    const look = new Map(cons.map(c => [c.a + '|' + c.b, c]).concat(cons.map(c => [c.b + '|' + c.a, c])));
    if (ids.length) C.heat($('#hm'), ids, (i, j) => { const c = look.get(ids[i] + '|' + ids[j]); return c ? c.rho : undefined; }, { extra: (i, j) => { const c = look.get(ids[i] + '|' + ids[j]); return c ? `<br>${nf(c.n)} genes` : ''; } });
    else $('#hm').innerHTML = `<div class="empty">${esc(t('none'))}</div>`;
  }

  // ---------- 对比 ----------
  const rank = a => { const o = a.map((v, i) => [v, i]).sort((p, q) => p[0] - q[0]), r = new Array(a.length); let i = 0; while (i < o.length) { let j = i; while (j + 1 < o.length && o[j + 1][0] === o[i][0]) j++; for (let k = i; k <= j; k++) r[o[k][1]] = (i + j) / 2; i = j + 1; } return r; };
  const pearson = (x, y) => { const n = x.length, mx = x.reduce((a, b) => a + b, 0) / n, my = y.reduce((a, b) => a + b, 0) / n; let sxy = 0, sxx = 0, syy = 0; for (let i = 0; i < n; i++) { sxy += (x[i] - mx) * (y[i] - my); sxx += (x[i] - mx) ** 2; syy += (y[i] - my) ** 2; } return sxy / Math.sqrt(sxx * syy); };
  async function pageCompare(main, params) {
    const T = TISSUES().slice().sort((a, b) => tn(a.name).localeCompare(tn(b.name), S.lang));
    const a = params.get('a') || T[0].slug, b = params.get('b') || (T.find(x => x.slug !== a && x.n_bench) || T[1]).slug, h = params.get('h') || 'H3';
    const opts = sel => T.map(x => `<option value="${x.slug}" ${x.slug === sel ? 'selected' : ''}>${esc(tn(x.name))}</option>`).join('');
    main.innerHTML = `<h1>${esc(t('cmp_title'))}</h1><p class="sub">${esc(t('cmp_sub'))}</p>
      <div class="toolbar"><select id="ca">${opts(a)}</select><span>×</span><select id="cb">${opts(b)}</select><label>${esc(t('cmp_h'))}</label><select id="ch">${['H1', 'H3'].map(x => `<option value="${x}" ${x === h ? 'selected' : ''}>${x} ${esc(t(x))}</option>`).join('')}</select></div>
      <div id="cbody"><div class="loading">${esc(t('loading'))}</div></div>`;
    const upd = () => location.hash = `#/compare?a=${$('#ca').value}&b=${$('#cb').value}&h=${$('#ch').value}`;
    ['#ca', '#cb', '#ch'].forEach(s => $(s).onchange = upd);
    const G = await getGenes(), ja = G.tissues.indexOf(a), jb = G.tissues.indexOf(b), M = h === 'H1' ? G.H1 : G.H3;
    const idx = []; for (let i = 0; i < G.genes.length; i++) if (M[i][ja] != null && M[i][jb] != null) idx.push(i);
    const x = idx.map(i => M[i][ja]), y = idx.map(i => M[i][jb]), rho = idx.length > 3 ? pearson(rank(x), rank(y)) : NaN;
    const both = idx.filter(i => Math.abs(M[i][ja]) > 3 && Math.abs(M[i][jb]) > 3), same = both.filter(i => Math.sign(M[i][ja]) === Math.sign(M[i][jb])).length;
    const cls = idx.map(i => Math.abs(M[i][ja]) > 3 && Math.abs(M[i][jb]) > 3 ? 1 : 0);
    const A = tBySlug(a), B = tBySlug(b);
    $('#cbody').innerHTML = `<div class="card"><h2>${esc(tn(A.name))} × ${esc(tn(B.name))} ${exportBtns('csc', 'compare_' + a + '_' + b)}</h2>
      <p>${esc(t('cmp_stat', { n: nf(idx.length), r: sg(rho), a: both.length ? `${same}/${both.length} (${pct(same / both.length)})` : '—' }))}</p><div id="csc"></div>
      <div class="legend"><span><i style="background:${C.css('--accent')}"></i>|t| &gt; 3 ${esc(t('both_sig'))}</span></div></div>`;
    C.scatter($('#csc'), { x, y, cls, colors: [C.css('--line2'), C.css('--accent')], zero: true, diag: true, xlab: `${tn(A.name)} · ${h} t`, ylab: `${tn(B.name)} · ${h} t`, label: k => `<b>${esc(G.genes[idx[k]])}</b><br>${sg(x[k])} / ${sg(y[k])}`, onClick: k => location.hash = '#/g/' + G.genes[idx[k]] });
  }

  // ---------- 分析（在界面里跑 run / living / batch） ----------
  const postJSON = async (u, body) => { const r = await fetch(u, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body) }); const j = await r.json(); if (!r.ok) throw new Error(j.error || r.status); return j; };
  const upload = (jid, file, name, onp) => new Promise((ok, bad) => {
    const x = new XMLHttpRequest(); x.open('POST', `api/upload?job=${jid}&name=${encodeURIComponent(name)}`);
    x.upload.onprogress = e => e.lengthComputable && onp(e.loaded / e.total);
    x.onload = () => x.status === 200 ? ok(JSON.parse(x.responseText)) : bad(new Error(x.responseText)); x.onerror = () => bad(new Error('upload failed')); x.send(file);
  });
  // 读样本表开头，识别列名、是否数值、类别取值
  async function headText(file, max = 4e6) {   // 只读开头；.gz 先在浏览器内解压。中文 Excel 存的 CSV 常是 GBK，UTF-8 解不开就按 GB18030 解（与后端一致）
    let bytes;
    if (!/\.gz$/i.test(file.name)) bytes = new Uint8Array(await file.slice(0, max).arrayBuffer());
    else {
      if (typeof DecompressionStream === 'undefined') return null;
      const rd = file.stream().pipeThrough(new DecompressionStream('gzip')).getReader(), parts = []; let n = 0;
      while (n < max) { const { value, done } = await rd.read(); if (done) break; parts.push(value); n += value.length; }
      rd.cancel().catch(() => {}); bytes = new Uint8Array(Math.min(n, max)); let k = 0;
      for (const p of parts) { const q = p.subarray(0, bytes.length - k); bytes.set(q, k); k += q.length; if (k >= bytes.length) break; }
    }
    try { return new TextDecoder('utf-8', { fatal: true }).decode(bytes, { stream: true }); }
    catch (e) { return new TextDecoder('gb18030').decode(bytes, { stream: true }); }
  }
  async function peek(file) {
    let raw; try { raw = await headText(file); } catch (e) { raw = null; }
    if (raw == null) return null;   // 浏览器无法解压时不做列名预检，交给后端读取
    const txt = raw.replace(/^\ufeff/, ''), lines = txt.split(/\r?\n/).filter(l => l.trim());
    if (txt.length >= 4e6) lines.pop();
    const sep = lines[0].includes('\t') ? '\t' : ',', cell = s => (s || '').trim().replace(/^"|"$/g, '');
    const head = lines[0].split(sep).map(cell), rows = lines.slice(1).map(l => l.split(sep).map(cell)), info = {};
    head.forEach((h, i) => { const v = rows.map(r => r[i]).filter(x => x && !/^(na|nan|null)$/i.test(x)), u = [...new Set(v)]; info[h] = { num: v.length > 0 && v.every(x => !isNaN(+x)), uniq: u.length <= 30 ? u.sort((a, b) => isNaN(a) || isNaN(b) ? String(a).localeCompare(b) : a - b) : null, n: u.length }; });
    return { head, info, nrows: rows.length };
  }
  const ST = { queued: 'c-warn', running: 'c-blue', done: 'c-good', error: 'c-bad' };
  async function pageAnalyze(main) {
    let st; try { st = await fetchJSON('api/status'); } catch (e) { main.innerHTML = `<h1>${esc(t('an_title'))}</h1><div class="empty">${esc(t('need_server'))}</div>`; return; }
    try { st.cat = await fetchJSON('api/gtex/catalog'); } catch (e) { st.cat = null; }
    S.status = st; const mode = S.anMode || 'run';
    const F = S.anForm && S.anForm.mode === mode ? S.anForm : (S.anForm = { mode, files: {}, cols: null, opts: { nboot: mode === 'batch' ? 0 : 200, expr_type: 'counts' }, papers: [{ paper_id: '', gtex_tissue: '', file: null }] });
    main.innerHTML = `<h1>${esc(t('an_title'))}</h1><p class="sub">${esc(t('an_sub'))}</p>
      <div class="modes">${['run', 'living', 'batch'].map(m => `<button class="mode ${m === mode ? 'on' : ''}" data-m="${m}"><b>${esc(t('an_mode_' + m))}</b><span>${esc(t('an_mode_' + m + '_d'))}</span></button>`).join('')}</div>
      <div class="card" id="anf"></div>
      <div class="card" style="margin-top:14px"><h2>${esc(t('jobs_title'))}</h2><div id="jobs"></div><p class="muted" style="font-size:14.5px;margin:8px 0 0">${esc(t('workspace', { p: st.home }))}</p></div>
      <details class="card" style="margin-top:14px" ${st.home_note ? 'open' : ''}><summary><b>${esc(t('ws_title'))}</b> <span class="muted" style="font-size:14.5px">${esc(st.home)}</span></summary>
        ${st.home_note ? `<div class="warnline">${esc(t('ws_note_' + st.home_note, { c: st.home_chosen || '' }))}</div>` : ''}${st.env_home ? `<div class="warnline">${esc(t('ws_env'))}</div>` : ''}
        <p class="muted" style="font-size:15.5px">${esc(t('ws_h'))}</p>
        <div class="fgrid"><label>${esc(t('ws_new'))}<input class="inp" id="wsp" value="${esc(st.home)}"></label></div>
        <label style="display:flex;gap:6px;align-items:center;font-size:15.5px;margin-top:6px"><input type="checkbox" id="wscopy" checked>${esc(t('ws_copy'))}</label>
        <div class="toolbar" style="margin-top:10px"><button class="btn" id="wspick">${esc(t('ws_pick'))}</button><button class="btn primary" id="wssave">${esc(t('save'))}</button><button class="btn" id="wsopen">${esc(t('ws_open'))}</button><button class="btn" id="wsreset">${esc(t('ws_reset'))}</button></div>
        <p id="wsmsg" class="muted" style="font-size:15.5px;margin:8px 0 0"></p></details>
      <details class="card" style="margin-top:14px" ${st.gtex ? '' : 'open'}><summary><b>${esc(t('gtex_title'))}</b> <span class="chip ${st.gtex ? 'c-good' : 'c-neu'}">${esc(st.gtex ? t('gtex_ok', { n: st.tissues.length }) : t('gtex_no'))}</span></summary>
        <p class="muted" style="font-size:15.5px">${esc(t('gtex_h'))}</p>
        ${st.cat ? `<h3 style="margin:14px 0 4px">${esc(t('dl_title'))}</h3>
        <p class="muted" style="font-size:14.5px;margin:0 0 8px">${esc(t('dl_sub', { s: st.cat.source }))}<br>${esc(t('dl_to', { p: saveTo(st.cat.counts_dir, st.cat.meta_dir, !st.cat.meta_present) }))}</p>
        <div class="checks dltiss">${st.cat.tissues.slice().sort((a, b) => tn(a.tissue).localeCompare(tn(b.tissue), S.lang)).map(x => `<label class="${x.local ? 'muted' : ''}"><input type="checkbox" data-dt="${esc(x.tissue)}" ${x.local ? 'checked disabled' : ''}>${esc(tn(x.tissue))} <small>${x.local ? '✓ ' + esc(t('dl_local')) : MB(x.bytes) + ' MB'}</small></label>`).join('')}</div>
        <div class="toolbar" style="margin-top:8px"><button class="btn sm" id="dlall">${esc(t('dl_sel_missing'))}</button><button class="btn sm" id="dlnone">${esc(t('dl_sel_none'))}</button><button class="btn primary" id="dlstart" disabled>⤓ ${esc(t('dl_start'))}</button><span id="dlsel" class="muted" style="font-size:14.5px"></span></div>
        <div id="dlprog"></div>
        <h3 style="margin:16px 0 4px">${esc(t('gtex_manual'))}</h3>` : ''}
        <div class="fgrid"><label>${esc(t('gtex_counts'))}<input class="inp" id="gc" value="${esc(st.counts_dir || '')}" placeholder="D:\\GTEx\\counts"></label>
        <label>${esc(t('gtex_meta'))}<input class="inp" id="gm" value="${esc(st.meta_dir || '')}" placeholder="D:\\GTEx\\meta"></label></div>
        <div class="toolbar" style="margin-top:10px"><button class="btn primary" id="gsave">${esc(t('save'))}</button><span id="gmsg" class="muted"></span></div></details>`;
    main.querySelectorAll('.mode').forEach(b => b.onclick = () => { S.anMode = b.dataset.m; pageAnalyze(main); });
    $('#gsave').onclick = async () => { $('#gmsg').textContent = t('loading'); try { const r = await postJSON('api/settings', { counts_dir: $('#gc').value, meta_dir: $('#gm').value }); $('#gmsg').textContent = r.ok ? t('gtex_ok', { n: r.tissues.length }) : '' + (r.error || ''); if (r.ok) setTimeout(() => pageAnalyze(main), 600); } catch (e) { $('#gmsg').textContent = '' + e.message; } };
    const wsMsg = (x, bad) => { $('#wsmsg').textContent = x; $('#wsmsg').className = bad ? 'warnline' : 'muted'; };
    $('#wspick').onclick = async () => {
      const api = window.pywebview && window.pywebview.api;
      if (!api || !api.pick_folder) return wsMsg(t('ws_no_picker'));
      try { const p = await api.pick_folder($('#wsp').value); if (p) $('#wsp').value = p; } catch (e) { wsMsg('' + e.message, true); }
    };
    $('#wssave').onclick = async () => {
      try { const r = await postJSON('api/home', { path: $('#wsp').value, copy: $('#wscopy').checked }); wsMsg(r.restart ? t('ws_saved', { p: r.path, n: r.copied }) : t('ws_same')); }
      catch (e) { wsMsg('' + e.message, true); }
    };
    $('#wsreset').onclick = async () => { try { const r = await postJSON('api/home', { reset: true }); wsMsg(t('ws_reset_ok', { p: r.path })); } catch (e) { wsMsg('' + e.message, true); } };
    $('#wsopen').onclick = () => postJSON('api/open', { home: true }).catch(() => { });
    if (st.cat) {
      const boxes = () => [...main.querySelectorAll('input[data-dt]:not(:disabled)')], rowOf = n => st.cat.tissues.find(x => x.tissue === n);
      const sel = () => {
        const on = boxes().filter(b => b.checked).map(b => rowOf(b.dataset.dt)), bytes = on.reduce((a, r) => a + r.bytes, 0) + (on.length && !st.cat.meta_present ? st.cat.meta.reduce((a, r) => a + r.bytes, 0) : 0);
        $('#dlsel').textContent = on.length ? t('dl_selected', { n: on.length, mb: MB(bytes) }) : ''; $('#dlstart').disabled = !on.length; return on;
      };
      boxes().forEach(b => b.onchange = sel);
      $('#dlall').onclick = () => { boxes().forEach(b => b.checked = true); sel(); };
      $('#dlnone').onclick = () => { boxes().forEach(b => b.checked = false); sel(); };
      const watch = rows => dlWatch($('#dlprog'), rows, () => pageAnalyze(main), sel);
      $('#dlstart').onclick = async () => {
        const on = sel(); if (!on.length) return; $('#dlstart').disabled = true;
        try { const r = await postJSON('api/gtex/fetch', { tissues: on.map(x => x.tissue) }); watch([...st.cat.meta, ...st.cat.tissues].filter(x => r.files.includes(x.file))); }
        catch (e) { $('#dlprog').innerHTML = `<div class="warnline">${esc(t('dl_fail', { e: e.message }))}</div>`; $('#dlstart').disabled = false; }
      };
      const S0 = st.cat.state;   // 打开本页时已有下载在进行：接着显示进度
      if (S0.active) watch([...st.cat.meta, ...st.cat.tissues].filter(x => (S0.current && S0.current.file === x.file) || S0.queue.some(q => q.file === x.file)));
    }
    drawForm($('#anf'), F, st); refreshJobs();
  }

  function drawForm(box, F, st) {
    const m = F.mode, o = F.opts, T = TISSUES().slice().sort((a, b) => tn(a.name).localeCompare(tn(b.name), S.lang));
    const fileF = (k, lab, help, req) => `<div class="fld"><div class="fl">${esc(lab)} <span class="chip ${req ? 'c-acc' : 'c-neu'}">${esc(t(req ? 'required' : 'optional'))}</span></div>
      <label class="btn filebtn">⤒ ${esc(t('pick_file'))}<input type="file" hidden data-f="${k}" accept=".tsv,.txt,.csv,.gz,.tab"></label> <span class="fname">${F.files[k] ? esc(F.files[k].name) + ` <span class="muted">(${(F.files[k].size / 1048576).toFixed(1)} MB)</span>` : `<span class="muted">${esc(t('none_sel'))}</span>`}</span>
      ${help ? `<div class="hint">${esc(help)}</div>` : ''}</div>`;
    const checks = (k, lab, list) => list.length ? `<div class="fld"><div class="fl">${esc(lab)}</div><div class="checks">${list.map(c => `<label><input type="checkbox" data-c="${k}" value="${esc(c)}" ${(o[k] || []).includes(c) ? 'checked' : ''}>${esc(c)}</label>`).join('')}</div></div>` : '';
    const tissueSel = (lab, list, val, attr) => `<div class="fld"><div class="fl">${esc(lab)}</div><select ${attr}><option value="">—</option>${list.map(x => `<option value="${esc(x)}" ${x === val ? 'selected' : ''}>${esc(tn(x))}</option>`).join('')}</select></div>`;
    let h = '';
    if (m === 'batch') {
      // 可选的组织：本机已有的 + GTEx v10 清单里的（本机没有的在开始分析时先下载）
      const have = new Set(st.tissues || []), cat = st.cat ? st.cat.tissues : [], size = n => (cat.find(x => x.tissue === n) || {}).bytes;
      const opts = [...new Set([...(st.tissues || []), ...cat.map(x => x.tissue)])].sort((a, b) => tn(a).localeCompare(tn(b), S.lang));
      if (!st.gtex && !st.cat) h += `<div class="warnline">${esc(t('gtex_h'))}</div>`;
      h += `<div class="fl" style="margin:6px 0">${esc(t('f_papers'))}</div><div style="overflow:auto"><table class="t"><tr><th>${esc(t('col_paper'))}</th><th>${esc(t('col_tissue'))}</th><th>${esc(t('f_list'))}</th><th></th></tr>
        ${F.papers.map((p, i) => `<tr><td><input class="inp" data-p="${i}" data-k="paper_id" value="${esc(p.paper_id)}" placeholder="Smith2020" style="width:140px"></td>
          <td><select data-p="${i}" data-k="gtex_tissue" data-redraw><option value="">—</option>${opts.map(x => `<option value="${esc(x)}" ${x === p.gtex_tissue ? 'selected' : ''}>${esc(tn(x))}${have.has(x) ? '' : ` ⤓ ${MB(size(x))} MB`}</option>`).join('')}</select></td>
          <td><label class="btn sm filebtn">⤒ ${esc(t('pick_file'))}<input type="file" hidden data-pf="${i}" accept=".tsv,.txt,.csv"></label> <span class="fname">${p.file ? esc(p.file.name) : ''}</span></td>
          <td><button class="btn sm" data-rm="${i}" ${F.papers.length < 2 ? 'disabled' : ''}>✕</button></td></tr>`).join('')}</table></div>
        <div class="toolbar" style="margin-top:8px"><button class="btn sm" id="padd">+ ${esc(t('f_add'))}</button></div>
        <div class="hint">${esc(t('f_pub'))}</div>`;
      const need = [...new Set(F.papers.map(p => p.gtex_tissue).filter(x => x && !have.has(x)))];
      if (need.length) {
        const bytes = need.reduce((a, x) => a + (size(x) || 0), 0) + (st.cat && !st.cat.meta_present ? st.cat.meta.reduce((a, r) => a + r.bytes, 0) : 0);
        h += `<div class="warnline">${esc(t('dl_batch', { mb: MB(bytes), list: need.map(tn).join('、') }))}</div>`;
      }
      h += `
        <div class="fgrid"><div class="fld"><div class="fl">${esc(t('f_nboot'))}</div><input class="inp" type="number" min="0" max="1000" step="50" data-o="nboot" value="${o.nboot}"></div></div>`;
    } else {
      h += `<div class="fgrid">${fileF(m === 'run' ? 'counts' : 'expr', t('f_counts'), t('f_counts_h'), true)}${fileF('samples', t('f_samples'), t('f_samples_h'), true)}</div>
        <div class="toolbar"><button class="btn sm" id="tpl">⤓ ${esc(t('sample_tpl'))}</button></div>`;
      if (F.cols) {
        const I = F.cols.info, H = F.cols.head, miss = !H.includes('sample') || !H.includes('age');
        const rest = H.filter(c => !['sample', 'age', 'sex'].includes(c)), nums = rest.filter(c => I[c].num), cats = rest.filter(c => !I[c].num || (I[c].uniq && I[c].uniq.length <= 6));
        h += `<p class="${miss ? 'warnline' : 'muted'}" style="font-size:14.5px">${miss ? '' + esc(t('need_cols')) : esc(t('cols_found', { n: H.length })) + '：' + H.map(esc).join(' · ')}</p>`;
        if (m === 'run') {
          const dc = o.death_col, du = dc && I[dc] && I[dc].uniq ? I[dc].uniq : [];
          h += `<div class="fgrid"><div class="fld"><div class="fl">${esc(t('f_death'))}</div><select data-o="death_col"><option value="">${esc(t('f_death_none'))}</option>${rest.map(c => `<option ${c === dc ? 'selected' : ''}>${esc(c)}</option>`).join('')}</select></div></div>
            ${checks('tech_cols', t('f_tech'), nums.filter(c => c !== dc))}${dc ? checks('h4', t('f_h4'), du) + checks('h5', t('f_h5'), du) : ''}`;
        }
        h += checks('cat_covs', t('f_cat'), cats.filter(c => c !== o.death_col)) + checks('num_covs', t('f_num'), nums.filter(c => c !== o.death_col && !(o.tech_cols || []).includes(c)));
      }
      h += `<div class="fgrid"><div class="fld"><div class="fl">${esc(t('f_label'))}</div><input class="inp" data-o="label" value="${esc(o.label || '')}"></div>
        <div class="fld"><div class="fl">${esc(t('f_exprtype'))}</div><select data-o="expr_type">${['counts', 'log', 'tpm'].map(x => `<option value="${x}" ${o.expr_type === x ? 'selected' : ''}>${esc(t('et_' + x))}</option>`).join('')}</select></div>
        ${tissueSel(t('f_gtex'), T.map(x => x.name), o.gtex_tissue, 'data-o="gtex_tissue"')}
        <div class="fld"><div class="fl">${esc(t('f_nboot'))}</div><input class="inp" type="number" min="0" max="1000" step="50" data-o="nboot" value="${o.nboot}"></div></div>`;
      if (m === 'run') h += `<div class="fgrid">${fileF('published', t('f_pub'), '', false)}${fileF('benchmark', t('f_bench'), '', false)}</div>`;
    }
    h += `<div class="toolbar" style="margin-top:14px"><button class="btn primary big" id="go">▶ ${esc(t('start'))}</button><span id="gomsg" class="muted"></span></div>`;
    box.innerHTML = h;
    // 事件
    box.querySelectorAll('input[data-f]').forEach(inp => inp.onchange = async () => {
      const f = inp.files[0]; if (!f) return; F.files[inp.dataset.f] = f;
      if (inp.dataset.f === 'samples') {
        F.cols = await peek(f); const H = F.cols ? F.cols.head : [];
        o.death_col = H.find(c => /death|hardy|dthhrdy|死亡/i.test(c)) || '';
        o.tech_cols = H.filter(c => /^rin$|isch|smrin|smtsisch/i.test(c) && F.cols && F.cols.info[c].num);
        o.h4 = []; o.h5 = []; o.cat_covs = H.filter(c => /^batch$|批次/i.test(c)); o.num_covs = [];
      }
      if (!o.label && (inp.dataset.f === 'counts' || inp.dataset.f === 'expr')) o.label = f.name.replace(/\.(tsv|csv|txt|gz)+$/gi, '');
      drawForm(box, F, st);
    });
    box.querySelectorAll('[data-o]').forEach(el => el.onchange = () => { const k = el.dataset.o; o[k] = el.type === 'number' ? +el.value : el.value; if (k === 'death_col') { o.h4 = []; o.h5 = []; o.tech_cols = (o.tech_cols || []).filter(c => c !== el.value); } drawForm(box, F, st); });
    box.querySelectorAll('input[data-o]').forEach(el => el.oninput = () => { o[el.dataset.o] = el.type === 'number' ? +el.value : el.value; });
    box.querySelectorAll('input[data-c]').forEach(el => el.onchange = () => { const k = el.dataset.c; o[k] = [...box.querySelectorAll(`input[data-c="${k}"]:checked`)].map(x => x.value); if (k === 'tech_cols') drawForm(box, F, st); });
    box.querySelectorAll('[data-p]').forEach(el => el.oninput = el.onchange = ev => { F.papers[+el.dataset.p][el.dataset.k] = el.value; if (ev.type === 'change' && el.hasAttribute('data-redraw')) drawForm(box, F, st); });
    box.querySelectorAll('input[data-pf]').forEach(el => el.onchange = () => { const p = F.papers[+el.dataset.pf]; p.file = el.files[0]; if (!p.paper_id && p.file) p.paper_id = p.file.name.replace(/\.(tsv|csv|txt)$/i, '').replace(/[^\w.\-]/g, '_'); drawForm(box, F, st); });
    box.querySelectorAll('[data-rm]').forEach(el => el.onclick = () => { F.papers.splice(+el.dataset.rm, 1); drawForm(box, F, st); });
    const add = box.querySelector('#padd'); if (add) add.onclick = () => { F.papers.push({ paper_id: '', gtex_tissue: '', file: null }); drawForm(box, F, st); };
    const tpl = box.querySelector('#tpl'); if (tpl) tpl.onclick = () => C.download(new Blob(['\ufeffsample\tage\tsex\tdeath_class\tischemic_time\trin\tbatch\nS1\t45\tF\t0\t520\t7.1\tA\nS2\t67\tM\t2\t610\t6.8\tB\n'], { type: 'text/tab-separated-values' }), 'samples_template.tsv');
    box.querySelector('#go').onclick = () => startJob(F, st, box);
  }

  async function startJob(F, st, box) {
    const msg = box.querySelector('#gomsg'), go = box.querySelector('#go'), m = F.mode, o = F.opts;
    const fail = s => { msg.innerHTML = `<span style="color:var(--bad)">${esc(s)}</span>`; go.disabled = false; };
    let files = [];   // [角色存储名, 文件]：同名文件分属不同角色或不同文章时也互不覆盖
    const store = (role, f) => role + '__' + f.name;
    if (m === 'batch') {
      if (!st.gtex && !st.cat) return fail(t('gtex_no'));
      const P =F.papers.filter(p => p.paper_id || p.file || p.gtex_tissue);
      if (!P.length || P.some(p => !p.paper_id || !p.gtex_tissue || !p.file)) return fail(t('col_paper') + ' / ' + t('col_tissue') + ' / ' + t('f_list'));
      files = P.map((p, i) => [store('p' + i, p.file), p.file]);
    } else {
      const ek = m === 'run' ? 'counts' : 'expr';
      if (!F.files[ek] || !F.files.samples) return fail(t('f_counts') + ' / ' + t('f_samples'));
      if (F.cols && (!F.cols.head.includes('sample') || !F.cols.head.includes('age'))) return fail(t('need_cols'));
      files = [ek, 'samples', 'published', 'benchmark'].filter(k => F.files[k]).map(k => [store(k, F.files[k]), F.files[k]]);
    }
    go.disabled = true; const jid = Date.now().toString(36) + Math.random().toString(36).slice(2, 8);
    try {
      const total = files.reduce((a, [, f]) => a + f.size, 0) || 1; let done = 0;
      for (const [nm, f] of files) { await upload(jid, f, nm, p => msg.textContent = t('uploading', { p: Math.round((done + p * f.size) / total * 100) + '%' })); done += f.size; }
      const sn = k => F.files[k] ? store(k, F.files[k]) : undefined;
      const opts = m === 'batch' ? { nboot: o.nboot ?? 0, papers: F.papers.filter(p => p.paper_id || p.file || p.gtex_tissue).map((p, i) => ({ paper_id: p.paper_id, gtex_tissue: p.gtex_tissue, list_file: store('p' + i, p.file) })) }
        : { ...o, counts: sn('counts'), expr: sn('expr'), samples: sn('samples'), published: sn('published'), benchmark: sn('benchmark') };
      await postJSON('api/run', { job: jid, mode: m, opts });
      msg.textContent = '✓ ' + t('st_queued'); go.disabled = false; refreshJobs();
    } catch (e) { fail(e.message); }
  }

  async function refreshJobs() {
    const box = $('#jobs'); if (!box) { clearInterval(S.poll); return; }
    let L; try { L = await fetchJSON('api/jobs'); } catch (e) { return; }
    const prev = S.jobState || {}; S.jobState = Object.fromEntries(L.map(j => [j.id, j.status]));
    if (L.some(j => j.mode === 'batch' && j.status === 'done' && prev[j.id] && prev[j.id] !== 'done')) loadServerPapers();
    const open = new Set([...box.querySelectorAll('.joblog[data-open="1"]')].map(x => x.dataset.id));
    const dur = j => { const s = Math.round(((j.finished || Date.now() / 1000) - (j.started || j.created))); return s >= 60 ? Math.floor(s / 60) + 'm' + (s % 60) + 's' : s + 's'; };
    box.innerHTML = L.length ? `<div style="overflow:auto"><table class="t"><tr><th>${esc(t('f_label'))}</th><th></th><th></th><th>${esc(t('k_tissues'))}</th><th></th></tr>${L.map(j => `<tr>
      <td><b>${esc(j.label)}</b><br><span class="muted" style="font-size:13px">${new Date(j.created * 1000).toLocaleString(S.lang)}</span></td>
      <td><span class="chip c-neu">${esc(t('an_mode_' + j.mode))}</span></td>
      <td><span class="chip ${ST[j.status]}">${j.status === 'running' ? '<span class="spin"></span>' : ''}${esc(t('st_' + j.status))}</span> <span class="muted" style="font-size:13px">${j.started ? dur(j) : ''}</span>${j.error ? `<div style="color:var(--bad);font-size:14.5px">${esc(j.error)}</div>` : ''}</td>
      <td style="font-size:14.5px">${esc(j.mode === 'batch' ? [...new Set((j.opts.papers || []).map(p => tn(p.gtex_tissue)))].join('、') : tn(j.opts.gtex_tissue || ''))}</td>
      <td style="white-space:nowrap">${(j.outputs || []).includes('report.html') ? `<a class="btn sm primary" target="_blank" href="jobs/${j.id}/out/report.html">${esc(t('view_report'))}</a> ` : ''}${j.mode === 'batch' && j.status === 'done' ? `<a class="btn sm primary" href="#/papers">${esc(t('to_papers'))}</a> ` : ''}
        <button class="btn sm" data-log="${j.id}">${esc(t('show_log'))}</button> <button class="btn sm" data-folder="${j.id}">${esc(t('open_folder'))}</button> ${['done', 'error'].includes(j.status) ? `<button class="btn sm" data-del="${j.id}">${esc(t('del'))}</button>` : ''}</td></tr>
      <tr class="joblog" data-id="${j.id}" data-open="${open.has(j.id) ? 1 : 0}" style="display:${open.has(j.id) ? 'table-row' : 'none'}"><td colspan="5"><div class="code" style="max-height:260px;overflow:auto"></div></td></tr>`).join('')}</table></div>` : `<div class="empty">${esc(t('no_jobs'))}</div>`;
    const showLog = async id => { const r = box.querySelector(`.joblog[data-id="${id}"]`), j = await fetchJSON('api/job?id=' + id), c = r.querySelector('.code'); c.textContent = j.log || '…'; c.scrollTop = c.scrollHeight; };
    open.forEach(showLog);
    box.querySelectorAll('[data-log]').forEach(b => b.onclick = () => { const r = box.querySelector(`.joblog[data-id="${b.dataset.log}"]`), on = r.dataset.open !== '1'; r.dataset.open = on ? 1 : 0; r.style.display = on ? 'table-row' : 'none'; if (on) showLog(b.dataset.log); });
    box.querySelectorAll('[data-folder]').forEach(b => b.onclick = () => postJSON('api/open', { id: b.dataset.folder }).catch(() => { }));
    box.querySelectorAll('[data-del]').forEach(b => b.onclick = async () => { if (confirm(t('del') + ' “' + (L.find(j => j.id === b.dataset.del) || {}).label + '”?')) { await postJSON('api/job/delete', { id: b.dataset.del }); refreshJobs(); } });
    clearInterval(S.poll); if (L.some(j => j.status === 'queued' || j.status === 'running')) S.poll = setInterval(refreshJobs, 2000);
  }

  // ---------- 说明与导出 ----------
  function pageAbout(main) {
    const B = S.index.benchmarks || [];
    main.innerHTML = `<h1>${esc(t('about_title'))}</h1>
      <div class="grid g2"><div class="card"><h2>${esc(t('run_title'))}</h2>
        <div class="code">python -I agecheck_cli.py run --counts my_counts.tsv --samples my_samples.tsv --death-col death_class --out out_dir
python -I agecheck_cli.py batch --papers papers.tsv --counts-dir GTEX_COUNTS --meta-dir GTEX_META --out out_batch
python -I agecheck_cli.py living --expr living_expr.tsv --samples living_samples.tsv --label "my cohort" --out out_living
python -I agecheck_cli.py view --counts-dir GTEX_COUNTS --meta-dir GTEX_META</div>
        <p class="muted" style="font-size:14.5px">README.md · ATTRIBUTION.md</p>
        <h2 style="margin-top:16px">${esc(t('nav_about'))}</h2>
        <div class="toolbar"><button class="btn" id="dls">⤓ ${esc(t('dl_summary'))}</button><button class="btn" id="dlb">⤓ ${esc(t('bench_title'))}</button></div>
        <h2 style="margin-top:16px">${esc(t('H1'))} … ${esc(t('H6'))}</h2>
        <table class="t">${['H1', 'H2', 'H3', 'H4', 'H5', 'H6'].map(h => `<tr><td class="mono">${h}</td><td>${esc(t(h))}</td></tr>`).join('')}</table>
        <p class="muted" style="font-size:14.5px;margin-top:10px">${esc(t('h_agree'))}</p></div>
      <div class="card"><h2>${esc(t('cite'))}</h2><p style="font-size:15.5px">GTEx Consortium, GTEx v10 (dbGaP phs000424). Hardy scale per GTEx donor annotations.</p>
        <table class="t"><tr><th>ID</th><th>${esc(t('license'))}</th></tr>${B.map(b => `<tr><td class="mono" style="white-space:nowrap">${esc(b.id)}<br><span class="muted" style="font-size:13px">${esc(b.source || '')}</span></td><td style="font-size:14.5px">${esc(String(b.license || ''))}</td></tr>`).join('')}</table></div></div>`;
    $('#dls').onclick = () => C.exportTSV(TISSUES().map(x => ({ ...x, h3: undefined, verdict: t(judge(x).chip) })), ['name', 'n', 'rho', 'vent_young', 'vent_old', 'similarity', 'sig_H1', 'sig_H3', 'flipped', 'n_bench', 'choice', 'verdict'], 'agecheck_tissue_summary');
    $('#dlb').onclick = () => C.exportTSV(B, Object.keys(B[0] || {}), 'agecheck_benchmarks');
  }

  // ---------- 启动 ----------
  (async function boot() {
    const th = store.get('ac_theme'); if (th) document.documentElement.dataset.theme = th;
    try { S.index = await fetchJSON('data/index.json'); await loadServerPapers(); }
    catch (e) { $('#app').innerHTML = `<div class="empty">data/index.json — ${esc(e.message)}<br><br>python -I tools/build_viewer_db.py --index-only</div>`; return; }
    shell(); route(); addEventListener('hashchange', route);
    let rt, lastW = innerWidth; addEventListener('resize', () => { clearTimeout(rt); rt = setTimeout(() => { if (Math.abs(innerWidth - lastW) > 80) { lastW = innerWidth; route(); } }, 300); });
  })();
})();
