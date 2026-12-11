# Validation / ��֤˵��

This release candidate contains **synthetic tests only**. It does not distribute private benchmarks or make claims based on unpublished trajectories.

��������ѡ��ֻ�����ϳɲ��ԣ����ַ���ʵ��׼�켣��Ҳ��ʹ��δ�����켣�����Ϊ��������������

## Tests / ����

Run after installation: `python -m unittest discover -s tests -v`.

| Area / ��Χ | Checks / ��� |
|---|---|
| Ideal ordering / �������� | All 22 exact variants on 100, 110, 111; correct variant and one domain / �����湲66�飬���������ȷ������ |
| Geometry / ���� | Whole-cell and individual periodic translations; invalid fractional/duplicate coordinates / �����ڼ���λ����ƽ�ơ����������ظ����� |
| Frozen rules / ������� | Local labels and fractions match the bundled legacy scoring/growth implementation at shared thresholds / ������ֵʱ��ǩ��ռ��һ�� |
| Domains / �� | Reconnect assigned same-variant sites; preserve antiphases and old unassigned holes / ͬ������ͨ�ϲ����������༰δ�����϶ |
| Layer diagnostics / ����� | Full randomized classification is non-veto; pure layered order remains assigned / ����������ղ������������ |
| Composition / ��� | Calibration binding, sublattice counts, pure compositions, explicit SRO channels / ��ֵ�󶨡��Ӿ������������ּ�SROͨ�� |
| Missing sites / ȱλ | Remove vacancy coordinates and use present-site denominator / �Ƴ���λ���ꡢʹ��ʵ��λ���ĸ |
| Interface / �ӿ� | NPZ round-trip without pickle, valid JSON nulls, CLI round-trip, no overwrite / ����pickle��JSONȱʧֵ��CLI������������ |

Local unit-test run: 22 tests passed on Python 3.12.3 with NumPy 2.3.5, Windows, CPU. The 66 ideal structures are subcases, not 66 additional test methods. The chosen synthetic lattice constant is an example setting, not a physical fit.

���ص�Ԫ���ԣ�Windows��CPU��Python 3.12.3��NumPy 2.3.5��22�����ͨ����66������ṹ�����е��Ӳ��ԣ����Ƕ���66�����Է������ϳɾ�����������ʾ����������������Ͻ����

## Portability / ������

The distribution must be tested from an extracted source archive and an isolated installation target outside the source directory, with the original project absent from the module search path. The tests and examples must use only that installed package, NumPy and the standard library.

������֤Ҫ�󣺴ӽ�ѹ���Դ�����������Դ��Ŀ¼֮��ĸ��밲װλ�����в��Ժ�ʾ����ģ������·�����ð���ԭ��Ŀ������ֻ��������װ��ı�����NumPy����׼�⡣

The package does not contain absolute host paths, real trajectory archives, external CE/Java code, server scripts, credentials or models. Distribution checks additionally verify that LICENSE, NOTICE and CITATION.cff are included; remote upload is a separate operation.

���ڲ�����������·������ʵ�켣�鵵���ⲿCE/Java���򡢷������ű���ƾ֤��ģ�͡��ַ���֤����� LICENSE��NOTICE��CITATION.cff �Ƿ�����ṩ��Զ���ϴ����ڶ������衣
