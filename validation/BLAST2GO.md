# Blast2GO의 GO 선별 기준과 AnnoStudio 비교

현재 공개된 OmicsBox 매뉴얼의 Blast2GO 방법과 Engine 기본값을 확인했다. DIAMOND 검색은 OmicsBox에서 고를 수 있는 검색 방식 중 하나다. 버전, 검색 도구, 사용자 설정에 따라 값이 바뀔 수 있다. 이 비교는 문서 조사이며 OmicsBox를 실행한 결과는 포함하지 않는다.

## 1. 먼저 유사한 단백질을 찾고 GO 후보를 모은다

|항목|OmicsBox의 DIAMOND 및 GO Annotation 기본값|이번 AnnoStudio 검증|
|---|---|---|
|검색 대상|기본 NR, Swiss-Prot 등 선택 가능|12종과 동일 서열을 제외한 Swiss-Prot|
|검색 모드|단백질 입력에는 blastp 선택|blastp|
|검색 민감도|More Sensitive|Sensitive|
|검색 E-value|10⁻³|10⁻⁵|
|검색 결과 수|질의당 최대 20개|최상위 1개|
|최소 국소 정렬 길이|33|별도 제한을 지정하지 않음|
|GO 주석용 E-value|10⁻⁶ 미만|별도 필터 없음|
|참조 서열 정렬 범위|기본 0%, 변경 가능|기본 검색 후 양쪽 80%를 가상 정책으로 비교|
|주석 단계 결과 수 제한|최대 500개를 고려하도록 설정, 실제 검색 결과 수 이내|최상위 1개만 사용|
|GO 기준 점수와 계층 가중치|55점과 5점|아직 미적용|

[DIAMOND 검색 설정](https://docs.omicsbox.biobam.com/latest/BLAST-Diamond/)과 [GO 주석 설정](https://docs.omicsbox.biobam.com/latest/Gene-Ontology-Annotation/)은 서로 다른 단계다. 예를 들어 검색에서 20개를 받으면 그 안에서 주석을 평가한다. 주석 단계의 500은 추가로 500개를 검색한다는 뜻이 아니다.

[GO Mapping](https://docs.omicsbox.biobam.com/latest/Gene-Ontology-Mapping/)은 여러 검색 결과의 단백질 식별자, 유전자 이름, UniProt 및 GO 교차참조 등을 이용해 질의별 GO 후보를 모은다. 동일한 단백질에 붙은 여러 GO도 각각 평가한다.

## 2. 각 GO 용어의 근거와 계층을 평가한다

[공식 GO Annotation 규칙](https://docs.omicsbox.biobam.com/latest/Gene-Ontology-Annotation/)은 직접 근거 점수와 상위 용어에 대한 기여 점수를 더한다.

- 직접 점수는 해당 GO를 지지하는 검색 결과의 유사도에 근거 코드 가중치를 반영한 최댓값이다. 단순히 정렬된 아미노산의 동일도만 대입하면 같은 계산이라고 보장할 수 없다.
- 상위 용어에 대한 점수는 그 노드로 모이는 하위 GO 용어 수에 GO 가중치를 곱한 값이다. 여러 단백질이 같은 GO를 반복해서 지지하는 횟수와 구별한다.
- GO 계층의 각 가지에서 기준 점수를 넘는 용어 중 가장 구체적인 것을 선택한다. Taxon을 지정하면 해당 분류군에서 허용되지 않는 GO를 제외할 수 있다.

|근거 예시|현행 Engine 가중치|유사도 70, 하위 용어 기여 0일 때|
|---|---:|---:|
|직접 실험 IDA, EXP|1.0|70점|
|서열 또는 구조 유사성 ISS, 직교 유전자 ISO|0.8|56점|
|전자 주석 IEA|0.7|49점|

기준 55점에서 첫 두 예시는 통과하고 IEA는 보류된다. 별도의 예로 직접 점수가 49점인 상위 용어에 하위 GO 두 개가 기여하면 49 + 2 × 5 = 59점이 된다. 이 점수는 선별 기준으로 쓰이며 정답일 확률을 나타내지 않는다. [2008년 원 논문 표 3](https://academic.oup.com/nar/article/36/10/3420/2410320)에서는 ISS에 0.9를 썼으므로 재현할 때 버전과 가중치 세트를 함께 기록해야 한다.

## 3. 도메인 근거를 별도로 합친다

[InterProScan의 Merge GOs](https://docs.omicsbox.biobam.com/latest/InterProScan/)는 도메인·패밀리 분석에서 연결된 GO를 기존 GO에 추가하거나 기존 결과를 뒷받침한다. 이 단계에는 질의와 최상위 검색 결과의 Pfam 집합이 정확히 같아야 한다는 조건이 없다.

AnnoStudio의 PyHMMER는 현재 Pfam 모델을 검사하고 Pfam ID를 기록한다. InterProScan 전체 또는 InterPro의 GO 연결 기능과는 범위가 다르다.

## 4. AnnoStudio에 적용할 후보

1. 현재 최상위 결과 한 건을 기준선으로 보존하면서 상위 5개와 20개를 비교한다. 검색 결과별 정렬 범위와 유사도, GO별 근거 코드를 보관한다.
2. 개별 GO에 대해 직접 지지 점수와 상위 용어 기여를 분리해 표시한다. GO 계층과 분류군 제약 자료는 버전을 지정한 로컬 파일로 관리한다.
3. GO와 연결 근거가 있는 도메인만 추가 주석에 사용한다. Pfam 검출만으로 특정 GO를 일괄 부여하지 않는다.
4. 양쪽 Coverage, Pfam 일치 여부, 근거 간 충돌은 검토 화면에 표시한다. 기능명과 개별 GO, Pfam 기록의 수락 여부를 나눈다.

위 항목은 검증할 설계 제안이다. 현행 앱의 기본값은 유지했다.
