# MT-LOD

[English](README.md) | [�����빫ʽ](docs/method.zh-CN.md) | [�ӿں������ʽ](docs/api.zh-CN.md)

**��ģ��ֲ�����ֽ⣨Multi-Template Local Order Decomposition��**���ڹ̶� FCC Slab �����ϵ� Pt/��Pt ��ѧ����������㷨�Ƚ� L1_0��L1_1��L1_2 ��22�־��Ծ���ģ�壬ͨ�����ռλУ׼������ֲ��������ͨ����롣

��ǰΪ**����Ԥ����**���������汾Ϊ `0.2.0.dev0`����ѧ�㷨�汾Ϊ `mt-lod-2.0.0`���ֿ�Ϊ [populuscathayana/mt-lod](https://github.com/populuscathayana/mt-lod)������ **AGPL-3.0-only**����������� [LICENSE](LICENSE)�������� [NOTICE](NOTICE)��

## ����֤������

Copyright (C) 2026 **populuscathayana**�����ƻ�ַ�ʱ�밴 AGPL-3.0 �������õ����ߡ���Ȩ������֤�������ַ����串�ǵ��޸İ棬�Լ�ͨ���������޸İ潻��ʱ����������֤�еĶ�ӦԴ���ṩ���񡣽�ʹ�ñ����������������빫���޹ص��о����ݻ����ġ�

�� MT-LOD ���ڿ��У��밴 [CITATION.cff](CITATION.cff) ��������������**ѧ���������󣬲��Ƕ�����������**����ǰ���� GitHub �û�������������д��δ�ṩ�����Ļ� DOI��

> populuscathayana (2026). MT-LOD: Multi-Template Local Order Decomposition (version 0.2.0.dev0) [Computer software]. https://github.com/populuscathayana/mt-lod

## ��������

- ������ NumPy �� Python �⣬����Ҫ Java��CE ģ�͡�GPU ��ԭ��Ŀ��
- ������������淶�����Լ��󶨼��κ���ֵ�У׼����
- �ֲ���ǩ����ͨ�롢ȫ��ģ�巴���������ο��������֡�
- ���������������ֳ����ɵĺϳ�ʾ����������ʵ�о��켣��ѵ��ģ�͡�����·����ʵ�ʼ�������
- ����22�����3���桢����ƽ�ơ����/��������ȱʧλ�㡢��������������еĲ��ԡ�

## ��װ������

��Ҫ Python 3.10+ �� NumPy 1.24+����ʹ���Լ�ѡ���� Python �������ڲֿ�Ŀ¼�� PowerShell ��ִ�У�

```powershell
$python = (Get-Command python).Source
$runArgs = @('-m', 'pip', 'install', '.')
& $python @runArgs
$runArgs = @('-m', 'mt_lod', 'demo', '--facet', '111', '--pattern', 'l11', '--output', 'outputs/demo111')
& $python @runArgs
$runArgs = @('-m', 'unittest', 'discover', '-s', 'tests', '-v')
& $python @runArgs
```

POSIX shell �еĵȼ�����Ϊ `python -m pip install .`��`python -m mt_lod demo --facet 111 --pattern l11 --output outputs/demo111` �� `python -m unittest discover -s tests -v`��

ʾ������ `input.npz`��`labels.npz`��`thresholds.npz`��`summary.json`������ܾ����Ƿǿ����Ŀ¼���ظ�ִ��ʱ�뻻һ��������ơ�Ĭ��ȫ���û�64�Ρ������û�16�Ρ�

�ٶ��������ղŵ����룺

```powershell
$runArgs = @('-m', 'mt_lod', 'analyze', 'outputs/demo111/input.npz', '--output', 'outputs/reanalyzed')
& $python @runArgs
```

��װ������뿪�ֿ�Ŀ¼���У�Ҳ�ṩ `mt-lod` ���ʾ�����������޸� Python �������������ݡ�

## Python �ӿ�

```python
import numpy as np
from mt_lod import SlabOrder
from mt_lod.synthetic import fcc_slab, occupation

slab = fcc_slab('100')
pt = occupation(slab, 'l10')  # 1 ��ʾ Pt��0 ��ʾ����Ԫ�صļ���
engine = SlabOrder(slab.q, slab.cell, slab.layer, a=slab.a)
calibration = engine.null_thresholds(pt, np.random.default_rng(42), permutations=64)
metrics, local = engine.classify(pt, calibration)
print(metrics['L10_fraction'], metrics['domain_count'])
```

����ʾ���� [basic_api.py](examples/basic_api.py) �� [vacancy_snapshot.py](examples/vacancy_snapshot.py)��Ҳ��ʹ�ü������� `SlabOrderV2`��Python ���� NumPy ���飬���� `NaN` ��ʾδ��������JSON ��дΪ `null`��

## ����ʱע��

1. `ordered_fraction` ��**���ļ������������������ռ��**������ĳ�� KMC ʵ���е���������ϸ��������ȡ�
2. ��ĸΪ���������λ��������λ����Ϊȱʧλ�㣬Ӧ�Ƴ���Ӧ���겢����У׼�����ܰѿ�λ����Ϊ��Ptԭ�ӡ�
3. `domain_count` ͳ��������ͬ����������ͨ����`legacy_seed_*` �� `domain_seed` ���������������������ڱȽϡ�
4. ��������ο�ֻ�ṩ��ϣ�����������ࣻ���ܵ��������������� Pt �����뱡������ṹ��
5. `global_LRO_max` ���� max(L1_0,L1_2)��`global_LRO_all_max` ������� L1_1����Щ��һ�������Ψһ���������оݡ�
6. ������ʹ�õ�ǰ����ռλ��ָ������У׼����ʹ�������ͬ������У׼�ο�������Ҳ����ʹ���޴��û�����ֵ�ı䡣

�ֲ����ཫ���з�PtԪ�غϲ���������ѡ SRO ��ݷ���Ŀǰ���� Pt/Fe/Ni/Cu ��Ԫ�ر��롣���ⲻ�����ԥ�ṹ���Զ�����ӳ�䣬���ƶϽṹ�γ���ʷ��Ҳ�����ֲ�����ռ�ȵ���ƽ���������

## �����뷢��״̬

����ʹ�ñ�׼�� `unittest`����������ֻ�� NumPy�����[��֤�ͷ���˵��](docs/validation.md)��[�Ķ���¼](CHANGELOG.md)��[Ӣ�ķ����ĵ�](docs/method.md)������Ԥ���治�����ѷ����ڿ����Ļ���ע�� DOI��
