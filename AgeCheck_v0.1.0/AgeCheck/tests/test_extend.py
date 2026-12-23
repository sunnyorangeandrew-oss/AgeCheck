"""扩展功能测试（合成数据）：自带死后数据（字段可选、文字类别的死亡方式、额外协变量）与活人数据模式。
运行：python -I tests/test_extend.py"""
import os, sys, tempfile
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from agecheck import core, data, recommend
from agecheck.cli import main


def _write(tmp, conf=True, n=300, p=500, with_tech=True):
    rng = np.random.default_rng(7); age = rng.uniform(20, 80, n)
    death = np.where(rng.uniform(size=n) < 1 / (1 + np.exp((age - 50) / 8)), '呼吸机', np.where(rng.uniform(size=n) < 0.5, '快速', '缓慢'))
    beta = rng.normal(0, 1, p); gam = rng.normal(0, 1, p); batch = rng.choice(['A', 'B'], n)
    L = 8 + np.outer(age / 10, beta) * 0.15 + (np.outer(death == '呼吸机', gam) if conf else 0) + rng.normal(0, 1, (n, p)) * 0.5
    C = np.round(np.exp(L)).astype(int)
    genes = [f'G{i}' for i in range(p)]; samp = [f's{i}' for i in range(n)]
    pd.DataFrame(C.T, index=genes, columns=samp).rename_axis('gene').to_csv(os.path.join(tmp, 'c.tsv'), sep='\t')
    S = pd.DataFrame(dict(sample=samp, age=age.round(1), sex=rng.choice(['F', 'M'], n), death=death, batch=batch))
    if with_tech: S['rin'] = rng.normal(7, 1, n).round(1)
    S.to_csv(os.path.join(tmp, 's.tsv'), sep='\t', index=False)
    pd.DataFrame(dict(gene=genes, z=beta)).to_csv(os.path.join(tmp, 'bench.tsv'), sep='\t', index=False)
    return beta


def test_user_flexible_fields():
    with tempfile.TemporaryDirectory() as tmp:
        _write(tmp)
        Y, g, m, spec = data.load_user(os.path.join(tmp, 'c.tsv'), os.path.join(tmp, 's.tsv'), death_col='death', tech_cols=['rin', 'ischemic_time'],
                                       cat_covs=['batch'], h4=['呼吸机'], h5=['快速'])
        assert spec['tech'] == ['rin'] and spec['death'] == 'death'
        full = core.handling_t(Y, m, spec); assert all(np.isfinite(full[k]).any() for k in ('H1', 'H2', 'H3', 'H4', 'H5', 'H6'))
        a = core.audit(m, spec); assert a['warnings'], a
        bz = pd.read_csv(os.path.join(tmp, 'bench.tsv'), sep='\t').set_index('gene').z
        conc = core.concordance(Y, g, m, [('b', bz)], nboot=30, full=full, spec=spec)
        assert conc[conc.handling == 'H3'].label.iloc[0] == '改善', conc


def test_user_no_death_column():
    with tempfile.TemporaryDirectory() as tmp:
        _write(tmp, with_tech=False)
        Y, g, m, spec = data.load_user(os.path.join(tmp, 'c.tsv'), os.path.join(tmp, 's.tsv'), death_col='none', tech_cols=[])
        full = core.handling_t(Y, m, spec); assert np.isnan(full['H3']).all() and np.isfinite(full['H1']).all()
        bz = pd.read_csv(os.path.join(tmp, 'bench.tsv'), sep='\t').set_index('gene').z
        conc = core.concordance(Y, g, m, [('b', bz)], nboot=10, full=full, spec=spec)
        assert conc[conc.handling == 'H3'].label.iloc[0] == '不可用'
        T = core.gene_table(full, g, len(m)); bm = pd.DataFrame([dict(id='b', reliability='高')])
        rec = recommend.recommend(conc, bm, core.audit(m, spec), core.compare(T)); assert rec['choice'] == 'both' and '无法做校正' in rec['why']


def test_cli_run_and_living():
    with tempfile.TemporaryDirectory() as tmp:
        beta = _write(tmp)
        main(['run', '--counts', os.path.join(tmp, 'c.tsv'), '--samples', os.path.join(tmp, 's.tsv'), '--tissue-label', 'synthetic',
              '--death-col', 'death', '--tech-cols', 'rin', '--cat-covs', 'batch', '--h4', '呼吸机', '--h5', '快速',
              '--benchmark', os.path.join(tmp, 'bench.tsv'), '--nboot', '20', '--out', os.path.join(tmp, 'out')])
        assert os.path.exists(os.path.join(tmp, 'out', 'report.html'))
        main(['living', '--expr', os.path.join(tmp, 'c.tsv'), '--samples', os.path.join(tmp, 's.tsv'), '--label', 'synthetic living',
              '--cat-covs', 'batch', '--out', os.path.join(tmp, 'liv')])
        z = pd.read_csv(os.path.join(tmp, 'liv', 'my_benchmark_z.tsv'), sep='\t').set_index('gene').z
        from scipy import stats
        assert stats.spearmanr(z, pd.Series(beta, index=[f'G{i}' for i in range(len(beta))])[z.index])[0] > 0.2


def test_residual_df_per_model():
    """H1、H3 的 p 值用各自模型的残差自由度（样本数 − 设计矩阵秩），不是统一的 n − 3"""
    from scipy import stats
    from agecheck.stats import bh
    with tempfile.TemporaryDirectory() as tmp:
        _write(tmp, n=40, p=200)
        Y, g, m, spec = data.load_user(os.path.join(tmp, 'c.tsv'), os.path.join(tmp, 's.tsv'), death_col='death', tech_cols=['rin'], cat_covs=['batch'])
        full = core.handling_t(Y, m, spec); n = len(m)
        # H1：截距 + 年龄 + 性别 + 批次 = 4 列；H3 再加死亡方式 2 个虚拟变量 + RIN = 7 列
        assert full.df['H1'] == n - 4 and full.df['H3'] == n - 7, full.df
        T = core.gene_table(full, g, n)
        for k in ('H1', 'H3'):
            want = bh(2 * stats.t.sf(np.abs(full[k]), full.df[k]))
            assert np.allclose(T[f'q_{k}'].values, want, equal_nan=True)
        old = bh(2 * stats.t.sf(np.abs(full['H3']), n - 3))
        assert (T.q_H3.values >= old - 1e-12).all() and (T.q_H3.values > old + 1e-9).any()   # 修正后不再偏宽松
        # 普通字典（无 .df）仍按旧规则，兼容旧调用
        assert np.allclose(core.gene_table(dict(full), g, n).q_H3.values, old, equal_nan=True)


def test_batch_list_source():
    """batch 的 list_source：重建名单不再填 n_published，改看 n_list"""
    with tempfile.TemporaryDirectory() as tmp:
        beta = _write(tmp)
        pd.DataFrame(dict(gene=[f'G{i}' for i in range(50)], direction=np.sign(beta[:50]))).to_csv(os.path.join(tmp, 'L.tsv'), sep='\t', index=False)
        pd.DataFrame(dict(paper_id=['P1', 'P2'], gtex_tissue=['Fake', 'Fake'], list_file=['L.tsv', 'L.tsv'], list_source=['published', 'reconstructed'])).to_csv(os.path.join(tmp, 'papers.tsv'), sep='\t', index=False)
        from agecheck import cli
        Y, g, m, _ = data.load_user(os.path.join(tmp, 'c.tsv'), os.path.join(tmp, 's.tsv'), death_col='death', tech_cols=['rin'])
        # 换成 GTEx 格式的样本信息（batch 按 GTEx 规格读 hardy、isch、rin）
        m = m.copy(); m['hardy'] = m['death'].map({'呼吸机': 0, '快速': 2, '缓慢': 4}).astype(int); m['isch'] = np.linspace(100, 900, len(m))
        orig = cli.data.load_gtex
        cli.data.load_gtex = lambda t, c, mm: (Y, g, m)
        try:
            main(['batch', '--papers', os.path.join(tmp, 'papers.tsv'), '--counts-dir', tmp, '--meta-dir', tmp, '--out', os.path.join(tmp, 'out')])
        finally:
            cli.data.load_gtex = orig
        S = pd.read_csv(os.path.join(tmp, 'out', 'batch_summary.tsv'), sep='\t').set_index('paper_id')
        assert list(S.list_source) == ['published', 'reconstructed']
        assert S.loc['P1', 'n_published'] == 50 and pd.isna(S.loc['P2', 'n_published']) and S.loc['P2', 'n_list'] == 50


def test_load_gtex_never_silently_empty():
    """读出 0 个基因时重读；一直如此则报错，不静默返回空结果"""
    good = (np.zeros((5, 3)), np.array(['A', 'B', 'C']), pd.DataFrame(index=range(5)))
    empty = (np.zeros((5, 0)), np.array([]), pd.DataFrame(index=range(5)))
    orig = data._load_gtex_once; calls = []
    try:
        seq = [empty, empty, good]
        data._load_gtex_once = lambda *a: (calls.append(1), seq[len(calls) - 1])[1]
        Y, g, m = data.load_gtex('X', '', ''); assert len(g) == 3 and len(calls) == 3
        data._load_gtex_once = lambda *a: empty
        try:
            data.load_gtex('X', '', ''); raise AssertionError('应当报错')
        except RuntimeError as e:
            assert '0 个基因' in str(e)
    finally:
        data._load_gtex_once = orig



def test_unidentifiable_age_gives_no_t():
    """年龄与协变量完全共线时不给 t（GPT 报告 #1）；仅非年龄列冗余时年龄 t 不受影响"""
    from agecheck.stats import ols_t
    rng = np.random.default_rng(1); n = 80; age = rng.uniform(2, 8, n); Y = rng.normal(size=(n, 5)) + age[:, None] * 0.3
    one = np.ones(n)
    _, _, t, df = ols_t(Y, np.column_stack([one, age, age])); assert np.isnan(t).all() and df == 78
    batch = (age > 5).astype(float); _, _, t2, _ = ols_t(Y, np.column_stack([one, batch, batch])); assert np.isnan(t2).all()
    sex = rng.integers(0, 2, n).astype(float)
    _, _, ta, _ = ols_t(Y, np.column_stack([one, age, sex])); _, _, tb, _ = ols_t(Y, np.column_stack([one, age, sex, sex]))
    assert np.allclose(ta, tb)
    m = pd.DataFrame(dict(age10=age, female=sex, age_copy=age))
    try:
        core.handling_t(Y, m, dict(core.GTEX_SPEC, death=None, tech=[], num=['age_copy'])); raise AssertionError('应当报错')
    except ValueError as e:
        assert '无法与协变量分开估计' in str(e)


def test_viewer_nboot_and_upload_names():
    """界面重抽次数 0 保留为 0（报告 #4）；不同角色的同名文件各自独立（报告 #2）"""
    from agecheck import viewer_server as vs
    with tempfile.TemporaryDirectory() as tmp:
        J = vs.Jobs.__new__(vs.Jobs); J.s = type('S', (), dict(gtex=False))(); J.dir = lambda jid: os.path.join(tmp, jid)
        ind = os.path.join(tmp, 'j1', 'in'); os.makedirs(ind)
        for f in ('counts__data.tsv', 'samples__data.tsv'): open(os.path.join(ind, f), 'w').write('x')
        a = J.build_argv('j1', 'run', dict(counts='counts__data.tsv', samples='samples__data.tsv', nboot=0))
        assert a[a.index('--nboot') + 1] == '0' and a[a.index('--counts') + 1] != a[a.index('--samples') + 1]
        a = J.build_argv('j1', 'run', dict(counts='counts__data.tsv', samples='samples__data.tsv'))
        assert a[a.index('--nboot') + 1] == '200'


def test_concordance_without_bootstrap_has_no_verdict():
    """nboot=0 时不能判“无差别”，应标“未重抽”"""
    with tempfile.TemporaryDirectory() as tmp:
        beta = _write(tmp); Y, g, m, spec = data.load_user(os.path.join(tmp, 'c.tsv'), os.path.join(tmp, 's.tsv'), death_col='death', tech_cols=['rin'])
        C = core.concordance(Y, g, m, [('b', pd.Series(beta, index=[f'G{i}' for i in range(len(beta))]))], nboot=0, spec=spec)
        L = set(C[C.handling != 'H1'].label); assert '无差别' not in L and '未重抽' in L



def test_direction_words():
    """名单方向可以是数值，也可以是 up/down、上调/下调"""
    s = core.signed_direction(pd.Series(['up', 'Down', '上调', '下调', '0.8', '-2.1', 'x'], index=list('abcdefg')))
    assert list(s.fillna(0)) == [1, -1, 1, -1, 0.8, -2.1, 0]


def test_job_file_concurrent_read_write():
    """界面频繁读任务列表时，后台写任务状态不能失败（Windows 上替换正在被读的文件会被拒绝）"""
    import threading
    from agecheck import viewer_server as vs
    with tempfile.TemporaryDirectory() as tmp:
        J = vs.Jobs.__new__(vs.Jobs); J.wlock = threading.Lock(); J.dir = lambda jid: os.path.join(tmp, jid)
        os.makedirs(os.path.join(tmp, 'j1')); J._write(dict(id='j1', status='queued', created=1)); errs, stop = [], threading.Event()
        def reader():
            while not stop.is_set():
                try: J.get('j1')
                except Exception as e: errs.append(e)
        ts = [threading.Thread(target=reader) for _ in range(4)]; [x.start() for x in ts]
        try:
            for k in range(400): J._write(dict(id='j1', status='running', n=k))
        finally:
            stop.set(); [x.join() for x in ts]
        assert not errs and J.get('j1')['n'] == 399

def test_gbk_csv_from_chinese_excel():
    """中文 Excel 另存的 CSV 是 GBK 编码：样本表里的中文死亡方式要能读出来，结果与 UTF-8 版一致"""
    with tempfile.TemporaryDirectory() as tmp:
        _write(tmp); S = pd.read_csv(os.path.join(tmp, 's.tsv'), sep='\t')
        S.to_csv(os.path.join(tmp, 's_gbk.csv'), index=False, encoding='gbk')
        a = data.load_user(os.path.join(tmp, 'c.tsv'), os.path.join(tmp, 's.tsv'), death_col='death')
        b = data.load_user(os.path.join(tmp, 'c.tsv'), os.path.join(tmp, 's_gbk.csv'), death_col='death')
        assert set(b[2]['death']) == {'呼吸机', '快速', '缓慢'} and np.allclose(a[0], b[0])


def test_workspace_location():
    """结果文件夹：默认位置不能写时退到备用位置；可在界面指定新位置并复制已有记录；指定的位置失效时提示"""
    from agecheck import viewer_server as vs
    with tempfile.TemporaryDirectory() as tmp:
        old = (vs.DEFAULT_HOME, vs.FALLBACK_HOME, vs.LOCATION_FILE, vs.HOME, os.environ.pop('AGECHECK_HOME', None))
        try:
            ro = os.path.join(tmp, 'ro'); open(ro, 'w').write('x')   # 同名文件占位，模拟无法创建的目录
            vs.DEFAULT_HOME, vs.FALLBACK_HOME, vs.LOCATION_FILE = os.path.join(ro, 'ws'), os.path.join(tmp, 'fb'), os.path.join(tmp, 'cfg', 'loc.txt')
            h, note = vs.pick_home(); assert h == os.path.abspath(vs.FALLBACK_HOME) and note == 'default_readonly'
            vs.HOME = h; os.makedirs(os.path.join(h, 'jobs', 'job123456')); open(os.path.join(h, 'settings.json'), 'w').write('{}')
            new = os.path.join(tmp, '我的 结果')
            r = vs.set_home(new); assert r['restart'] and r['copied'] == 1 and os.path.isdir(os.path.join(new, 'jobs', 'job123456'))
            assert vs.pick_home() == (os.path.abspath(new), '')
            open(vs.LOCATION_FILE, 'w', encoding='utf-8').write(os.path.join(ro, 'gone'))
            assert vs.pick_home()[1] == 'chosen_unavailable'
            for bad in (os.path.join(ro, 'x'), '', '  ', 'relative\\dir'):   # 不能写、空、相对路径都要拒绝
                try: vs.set_home(bad); assert False, bad
                except ValueError: pass
            vs.reset_home(); assert vs.chosen_home() is None
        finally:
            vs.DEFAULT_HOME, vs.FALLBACK_HOME, vs.LOCATION_FILE, vs.HOME, env = old
            if env: os.environ['AGECHECK_HOME'] = env


if __name__ == '__main__':
    for name, f in list(globals().items()):
        if name.startswith('test_'): f(); print('PASS', name, flush=True)
    print('ALL_EXTEND_TESTS_PASSED')
