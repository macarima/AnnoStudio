# 최상위 히트 + GO 근거 평가

**Top Hit + GO Evidence Review**는 최상위 히트의 주석을 유지하고 각 GO 용어의 근거를 따로 평가한다. Preview 3의 GO 설정과 기존 검증 보고서에서 **D**로 표시한 방식이다.

[한국어 흐름도](../docs/images/workflow-ko.png) · [English workflow](../docs/images/workflow-en.png)

## 로컬 DIAMOND 기본 분석

1. 기존 단일 검색 경로를 그대로 호출한다. DIAMOND blastp Sensitive, 최대 1개, E-value 10⁻⁵ 조건이다. hit, 기능명, GO와 정렬 수치는 이 검색에서만 가져온다.
2. 별도 More Sensitive 검색에서 최대 20개, E-value 10⁻³을 사용한다. 검토 분류에는 정렬 길이가 33 이상이고 E-value가 10⁻⁶ 미만인 히트만 사용한다. DiamondScore는 이 필터를 적용하기 전의 전체 보조 검색 결과로 계산한다. 두 검색의 캐시 키와 분석 기록은 분리된다. 캐시가 없을 때는 Top 1 단독보다 추가 검색 비용이 든다.
3. 단일 검색의 원래 정렬로 양쪽 정렬 범위를 계산한다. Top 1 접근번호가 보조 검색에 없어도 원래 GO를 유지한다. Top 1 자체가 없으면 보조 검색에서 찾은 단백질의 이름이나 GO를 이식하지 않는다. Pfam 검출 결과는 그대로 남는다.
4. 0.5.0부터 이 방식이 기본값이다. 검토 분류나 지표값에 따라 GO 용어를 추가하거나 삭제하지 않는다. 비교 대상인 C 방식은 자체적으로 대표 히트를 선정하고 근거를 판정한다. 예제는 TSV 기반이므로 최상위 1개로 실행한다.

## 논문에서 가져온 지표와 적용 범위

|근거|AnnoStudio에 적용한 방법|적용 범위와 차이|
|---|---|---|
|[Götz 등, Blast2GO, 2008](https://academic.oup.com/nar/article/36/10/3420/2410320)|유사도, 정렬 범위, GO 계층, 근거 코드를 함께 검토한다.|기본 방식에서는 이 정보로 Top 1의 GO 집합을 다시 선택하지 않는다.|
|[Kulmanov와 Hoehndorf, DeepGOPlus, 2020, 2.2.3절 식 (3)](https://academic.oup.com/bioinformatics/article/36/2/422/5539866)|DiamondScore는 해당 GO를 지지하는 hit의 비트 점수 합을 전체 비트 점수 합으로 나눈 값이다.|로컬 Swiss-Prot, 최대 20개, E ≤ 0.001, 접근번호당 최고 비트 점수 하나를 사용한다. 신경망 부분은 사용하지 않는다.|
|[Törönen 등, PANNZER2, 2018, Homology search](https://doi.org/10.1093/nar/gky350)|동일도 ≥40%, 질의 및 대상 정렬 범위 각각 ≥60%를 확인한다.|원 논문의 검색 필터를 Top 1의 참고 지표로 사용한다. 범위는 각 서열에서 정렬 양 끝을 포함한 길이를 전장으로 나눈 값이다.|
|[GO 관계 규칙](https://geneontology.org/docs/ontology-relations/)|동일 분야의 is_a와 part_of를 따라 상위 GO에 지지를 전달한다.|MF, BP, CC를 구분하고 직접 지지와 하위 용어만을 통한 지지를 분리한다.|
|[GO 외부 매핑](https://geneontology.org/docs/download-mappings/)|Pfam2GO 연결과 DAT의 해당 GO 출처가 InterPro 또는 Pfam이면 중복 가능성을 표시한다.|이번 로컬 pfam2go 파일의 머리말도 InterPro2GO에서 생성했음을 밝힌다. 같은 원자료를 썼는지 각 주석별로 확정할 수는 없다.|

DiamondScore는 위 보조 검색의 **전체** 결과를 사용한다. 33개 잔기 및 E < 10⁻⁶ 필터는 아래 검토용 분류에서만 적용한다. 유효한 직접 GO와 그 상위 GO를 접근번호마다 한 번씩 센다. GO가 없는 hit도 분모에 들어간다. 원래 Top 1이 보조 검색에 있을 때 그 지지도 포함한다. 자체 민감도 분석인 'Top 1 제외'에서는 원래 접근번호의 분자와 분모 기여분을 모두 뺀다. 해당 항목이 보조 검색에 없으면 두 값은 같다. 분모가 없거나 GO가 유효하지 않으면 빈칸으로 내보낸다. 점수는 정답 확률로 보정하지 않았다.

## AnnoStudio의 실험적 분류 규칙

아래 숫자는 이번 버전의 자체 설정이다. 검토용 검색에서 접근번호별 기존 지지 수(support, others)를 보존하고, 별도로 Top 1과 다른 TaxID별로 같은 GO 분야에 유효한 근거가 있는 경우만 센다. TaxID 누락, ND, 가중치가 0이거나 알 수 없는 코드는 분류군 투표에서 제외한다. 한 TaxID가 둘 다 지지하면 직접 일치를 우선한다. 서로 다른 TaxID도 같은 연구나 주석 전파 경로를 공유할 수 있다.

1. **검토 필요**를 먼저 판정한다. 유효하지 않은 GO, 양쪽 중 어느 한 정렬 범위라도 50% 미만, 두 Pfam 집합이 비어 있지 않으면서 공통 항목 없음, 불명확한 기능명, 부적절한 근거 코드, 비교 가능한 TaxID가 3개 이상이나 직접·하위 지지가 모두 없음 중 하나라도 해당하면 표시한다.
2. **복수 근거**는 직접 일치 TaxID가 최소 2개이고 비교 가능한 TaxID의 50% 이상이어야 한다. 추가로 Top 1의 실험 근거 코드 또는 출처를 확인하고 위 중복 가능성을 제외한 직접 Pfam2GO 연결이 있어야 한다.
3. **추가 지지**는 그 외에 직접 일치, 하위 GO 지지 또는 위 조건의 Pfam2GO 지지가 있는 경우다.
4. 추가 지지가 없으면 비교 가능한 TaxID 유무에 따라 **단일 출처**와 **비교 자료 없음**을 구분한다. 비교 자료가 없는 항목의 신뢰도는 미정이다.

## 재현과 감사

[기존 검증](REPRESENTATIVE.md)의 고정 정렬 및 Pfam 검출을 재사용한다. 이전 D는 results/five에 보관하고 새 결과는 results/refined에 기록한다. GO 비교는 예측을 마친 뒤에만 수행한다.

    python -m validation.five
    python -m validation.five_metrics
    python -m validation.refine

analysis.json은 도구 버전, 입력 파일 해시, 검색 옵션, 지표의 DOI와 분류 설정을 기록한다. go_scores.tsv는 분자, 분모, Top 1 기여분, GO 출처와 분류군별 집계를 담는다. support_hits.tsv는 엄격한 검토 필터를 통과한 보조 hit 및 원래 Top 1을 표시한다. 전체 DiamondScore를 다시 계산하려면 필터 적용 전 보조 검색 정렬을 사용한다. [실험 보고서](results/refined/report.md)에 지표별 한계와 종별 분석을 정리했다.
