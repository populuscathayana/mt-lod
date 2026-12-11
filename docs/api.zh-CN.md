# �ӿں������ʽ

[English](api.md)

## ������ռλ

| ���� / NPZ���� | ��״ | ���� |
|---|---|---|
| `q` | `(N,3)` | ����������������ϵ�е�FCC�������꣬�� `a/2` Ϊ��λ��ÿ������ͱ���Ϊż�� |
| `cell` | `(3,3)` | ����Ϊ����ʸ�����ѿ������ꡢ��λangstrom��ǰ�����ų����ڱ��� |
| `layer` | `(N,)` | ������ֵ���ǩ�������±��浽�ϱ����˳���ţ��ɲ����� |
| `pt` | `(N,)` | ��ֵ��ѧռλ��1=Pt��0=��������Ԫ�صļ��� |
| `a` | ���� | ����FCC����������λangstrom��ʡ��ʱΪ3.9 |
| `species` | `(N,)`����ѡ | SRO����0=Pt��1=Fe��2=Ni��3=Cu�������� `pt` һ�� |

ǰ�����������귽�����ڣ��������򲻰�װ������ƽ�Ʊ�����22������ģ�����ݣ�ÿ������λ��ֻ�ܳ���һ�Ρ����������ݲ�Ϊ `1e-7`�����ܰ������ԥ��ĵѿ�������ֱ����Ϊ `q`��

��С���ڰ����ܰѶ���������Ϊͬһλ�㡣Ӧʹ�����������ھӴ��ڵľ�����ʾ���������������ݳߴ磬�ں������ʱ�����������ര�ڡ�

���п�λ����ͬʱ�Ƴ����� `q`��`layer`��`pt`��`species` �е��У������½����������ֵ��`cell` ���䡣��ʱռ�ȷ�ĸΪʣ��ʵ��λ�����������Զ�����ԭ���������λ������

## ���ĵ���

```python
engine = SlabOrder(q, cell, layer, a=3.9)
cal = engine.null_thresholds(pt_reference, rng, permutations=64)
metrics, local = engine.classify(pt, cal)
global_metrics = engine.global_order(pt)
sro_metrics = engine.sro(species)
diagnostics, trials = engine.layer_reference(pt, cal, rng, permutations=16)
layers, domain_layers = engine.layer_profiles(pt, local)
```

��ֵ����󶨹淶���Ρ�λ��˳��Pt�������㱣��У׼���󶨸���Pt����������v2������������δ�󶨼��εľ���ֵ�����顣ͬһ����/����¿ɸ���У׼���ı伸�λ���ֺ��������У׼��

����ģ��� `RULES` ���ڼ�¼����ʵ�ֵ��оݣ����ǹ����÷����εĹ����ӿڡ������� `canonical_pt` �ǿ�ѡ��Java-shuffle��ֵ���ݹ��ߣ�����ҪJava���л�������**����CLIĬ��ʹ�õ�У׼�ο�**��

## ����ֶ�

| �ֶ� | ���� |
|---|---|
| `L10_fraction`��`L11_fraction`��`L12_fraction` | ���ѷ������͵�λ��ռ�ȣ���ĸΪN |
| `L10_eta`��`L11_eta`��`L12_eta` | �����ѷ���λ���ƽ��ԭʼ�Ӿ��񷴲�޸�����ʱΪNaN |
| `ordered_fraction` | �����ѷ���ռ��֮�� |
| `interface_fraction` | �������ֳ���95%��ֵ��δ�����λ�㣻�����Ա�ǩ�����Ƕ���ȷ�ϵļ������ |
| `disordered_fraction` | ʣ�����źű�������֤������������ṹ |
| `strong_signal_fraction` | `1 - disordered_fraction` |
| `domain_count`��`largest_domain_fraction`��`mean_domain_sites` | ����ͬ������ͨ���ͳ�� |
| `legacy_seed_*` | ��������������ͳ�ƣ����ڶ��� |
| `global_LRO_max` / `global_LRO_all_max` | ���� / ����L1_1��ȫ�ֹ�һ���������ֵ |
| `fcc_sublattice_h_Pt_fraction`��`fcc_sublattice_h_sites` | �ĸ�FCC�Ӿ�����Ե�Pt������λ������h=0..3 |

`local` ������0��ʼ�� `label`��`domain`��`domain_seed`���Լ� `eta`��`gain`��`gap` ��λ���顣����ǩ��ʾδ���䣻ֻ�зǸ���ǩ�ſ��� `NAMES[label]` ��ģ����������ֻ�ڵ�����������Ч�����ǿ�ʱ��׷�ٵ����ݡ�

���ڲο���ÿ��ָ���ṩ��ֵ������SD��95%/99%��λ���۲���ο���ֵ����С�ڹ۲�ľ�����������ǲ�����������������Ҳ����У׼���������Լ��顣���ͳ����������ṩλ������Pt��������Slab����ĸ߶ȡ�

## �����ո߲�ӿ�

`mt_lod.analysis.analyze_snapshot(...)` ���ܷ��ࡢȫ��ָ�ꡢ��ѡSRO�����ڲο��Ͳ����档�� `layer_permutations=0` ���������ڲο������ı������ࡣ`load_snapshot` ʹ�� `allow_pickle=False`����������ⲿ·����Python����

`write_result` Ҫ���½����Ŀ¼�������

- `summary.json`���汾�����ӡ����Ρ�ָ�ꡢ���������β�������ο���
- `labels.npz`����λ������飻
- `thresholds.npz`�����ִ��ڵ�q99/q95���飻
- `input.npz`��CLI����ı������롣

�����������ƶϳ���ԭʼ�ļ�����·����δ��������JSON��дΪ `null`����Python�ӿ��б���Ϊ `NaN`��
