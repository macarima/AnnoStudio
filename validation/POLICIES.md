# 기능 주석 도구는 어떤 근거로 후보를 고르는가

같은 서열에 이름을 붙이는 일과 여러 GO 용어 중 하나를 선택하는 일은 다른 문제다. 아래 표는 문헌 및 공개 구현에서 확인한 기준이다. 이 도구들을 12종에 직접 실행한 결과는 포함하지 않는다.

|도구|선택 단위와 정책|AnnoStudio에서 검증할 점|
|---|---|---|
|[eggNOG-mapper 사용 설명서](https://github.com/eggnogdb/eggnog-mapper/blob/main/USAGE.md)|직교 유전자 관계를 이용한다. 분류 범위와 일대일 등 허용할 관계를 선택할 수 있다. 공개 main 브랜치의 closest 설정은 각 주석 출처에서 정보가 있는 가장 가까운 단계의 공여자를 사용한다.|유사한 단백질 20개가 같은 유전자군의 복제본일 경우 독립적 근거로 취급하면 과대평가할 수 있다. 직교 유전자 정보가 있을 때 별도 표시할 수 있다.|
|[PANNZER2 원 논문](https://academic.oup.com/nar/article-pdf/46/W1/W84/25110576/gky350.pdf#page=2)|2018년 논문에서 최대 100개 후보, 동일도 40% 이상, 양쪽 정렬 범위 각 60% 이상을 사용했다. 필터를 통과한 단백질 집단에서 GO의 풍부도를 평가하며 당시 기본 점수 방식은 ARGOT이다.|우리의 단순 지지 비율을 배경 빈도와 비교해 흔한 GO가 얻는 이점을 확인한다. 논문 수치는 특정 버전의 설정이다.|
|[EnTAP 2.2 유사성 검색](https://entap.readthedocs.io/en/latest/Running_EnTAP/Execution/execution_sim_search.html)|E-value, 정렬 범위, 오염 의심 분류군, 목표 생물과의 분류학적 근접성, 단백질 설명의 정보량으로 대표 검색 결과를 고른다.|기능명 추천 때 uncharacterized 등의 설명과 구체적인 이름을 구분한다. 여러 GO 선택에 그대로 적용할 이유는 없다.|
|[InterPro2GO](https://www.ebi.ac.uk/GOA/InterPro2GO)|큐레이터가 해당 패밀리 전반에 적용할 수 있는 가장 구체적인 GO를 연결한다. 서명 검출을 통해 GO가 자동으로 전이될 수 있다.|검출한 도메인마다 근거가 있는 GO 연결만 제시한다. 다른 데이터에서 같은 매핑을 이미 사용했다면 두 근거가 상관될 수 있다.|
|[UniRule 설계 자료](https://www.ebi.ac.uk/drupal_legacy_assets/groups/uniprot/posters/arenaux_unirule_poster_ISMB_2017.pdf#page=1)|InterPro 서명과 분류 제약 같은 조건을 논리식으로 조합하고 충족하는 단백질에 기능명, GO 등 규칙별 주석을 부여한다.|강한 제한 조건과 점수의 역할을 분리한다. 예를 들어 분류군상 불가능한 기능이 단순히 여러 표를 얻어 통과하지 않도록 검토한다.|
|[Blast2GO의 GO 선택 규칙](https://docs.omicsbox.biobam.com/latest/Gene-Ontology-Annotation/)|GO 용어별 유사도와 근거 코드, 하위 GO의 기여를 계산한다. 각 가지에서 기준을 넘는 가장 구체적인 용어를 선택한다.|공개 규칙을 바탕으로 한 A와 지지 비율·Pfam 근거를 더한 B를 같은 검색 결과로 비교했다.|

## 구현한 두 정책

공통 입력은 DIAMOND blastp More Sensitive의 상위 20개 검색 결과다. 검색 E-value는 10⁻³이고, 주석 단계에서 길이 33 미만 또는 E-value 10⁻⁶ 이상인 정렬을 제외한다. 참조 단백질별로 대표 정렬 하나를 사용한다. [OmicsBox 검색 설정](https://docs.omicsbox.biobam.com/latest/BLAST-Diamond/)을 참고했다.

**A는 공개 규칙의 로컬 구현이다.** UniProt DAT에 명시된 각 GO의 증거 코드를 읽는다. 정렬 길이 대비 양의 점수를 받은 위치의 비율을 백분율로 구하고, 근거 가중치를 곱한 최댓값을 직접 점수로 사용한다. [기본 가중치 표](BLAST2GO.md)를 따르고 고처리량 실험 코드는 1로 두었다. 미지원 코드는 무시한다. 같은 GO 영역의 is_a, part_of 관계를 따라 서로 다른 하위 GO가 둘 이상이면 하위 GO 수 × 5를 더한다. 여러 경로로 만나는 용어는 한 번만 센다. 55점을 초과한 용어에서 더 구체적인 하위 용어가 함께 통과한 경우 상위 용어를 제거한다. 루트, 폐기된 용어, 직접 주석 금지 용어를 제외한다.

**B는 A의 기준 점수에 두 항목을 더하고 같은 방식으로 최종 용어를 고른다.**

- 전달할 수 있는 GO가 있는 서로 다른 참조 단백질 수를 n으로 둔다. 그중 해당 GO 또는 하위 GO를 지지하는 단백질 비율을 p로 둔다. n이 2 이상이면 10 × (2p − 1)점을 더한다. 하나뿐이면 보정하지 않는다.
- 질의에서 PyHMMER로 검출된 Pfam과 해당 GO 번호가 [Pfam2GO](https://current.geneontology.org/ontology/external2go/pfam2go)에 직접 연결되면 10점을 한 번만 더한다. 해당 매핑이 없을 때 추가 감점은 없다. Pfam만으로 새 GO를 생성하지 않는다.

위 ±10점과 10점은 이번에 고정한 탐색적 값이다. GO 그래프는 [go-basic.obo](https://current.geneontology.org/ontology/go-basic.obo)의 2026-07-26 배포본, Pfam2GO는 2026-07-06 파일이다. 전체 모델에 대한 분류군 제약과 직교 유전자 판정은 적용하지 않았다. OmicsBox 자체의 GO Mapping 데이터베이스, 내부 구현 및 결과와 동등성을 검증하지 않았다.

## 재현

[12종 검증](EXPANDED.md)에서 생성한 FASTA, GFF3, 12종 제외 검색 DB와 Pfam 결과를 재사용한다. 예측이 끝난 뒤 실험 GO를 대조한다. 주 표본은 유전자 단위, 추가 표본은 단백질 접근번호 단위다. 결과 파일은 validation/results/paired에 저장한다.

    python -m validation.paired
    python -c "from validation.paired import extra; extra()"
    python -m validation.paired_metrics
    python -m validation.paired_controls

a 및 b의 analysis.json에 입력 해시, 정렬 해시, 사용한 가중치를 기록한다. 보조 대조 시험은 go_scores.tsv와 동일 검색의 첫 번째 적격 hit로 계산한다. 원래 입력에서 측정한 실험 GO 자료에는 분야별·종별 편향이 있다. 독립적인 정답 자료가 확보되기 전에는 점수를 예측이 맞을 확률로 해석할 수 없다.
