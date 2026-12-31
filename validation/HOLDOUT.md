# AnnoStudio 0.5.0 · D 방식의 새 12종 검증

> 이 문서는 검증 당시의 기록입니다. 로컬 실험 파일과 개별 예측 데이터는 공개 저장소에서 제외했습니다.

목표는 규칙을 고정한 상태에서 다른 생물종으로 옮겨도 복수 근거 집단의 실험 GO 일치율이 단일 출처보다 높은지 확인하는 것이다. 사전 계획 (`results/holdout/protocol.json`)은 로컬 파일에 남겼다. 외부에 사전 등록한 연구는 아니다.

## 고정과 데이터 분리

1. 고정 기록 (`results/holdout/freeze.json`)은 분석 코드와 실행 파일, DB, GO 그래프, Pfam2GO의 SHA-256, 이전 분석 옵션과 D 판정값을 담고 있다. 판정 코드 사본 (`results/holdout/snapshot/anno/representative.py`)도 남겼다. 예측 시 이전 실행의 옵션, 판정 설정, 도구 버전과 결과 보존을 다시 점검한다.
2. 후보종의 분류군과 실험 GO 보유량을 먼저 조사했다. 세 포유류와 조류·양서류·곤충, 네 식물, 균류, 섬모충을 포함해 12종을 선정했다. 표본은 Swiss-Prot 기본 접근번호 단위다. 개별 단백질 선택에 GO 유무를 사용하지 않는다. 42|접근번호 문자열의 SHA-256 순으로 종별 최대 1,000개를 뽑는다. 이전 주·보조 표본의 완전 동일 서열을 제외하고, 새 표본 안에서도 종을 가로질러 서열 중복을 제거한다. 동률 서열은 먼저 채택되는 항목을 쓴다. 수량과 TaxID (`results/holdout/sample_sizes.tsv`)와 표본별 해시 (`results/holdout/samples.json`)를 보관한다.
3. 이전 검증에 쓴 524,759개 참조 항목에서 새 종과 아종을 학명·종 코드·TaxID로 제거하고, 다른 생물이라도 새 표본과 완전히 동일한 서열을 추가 제거한다. 메타데이터 파일에는 남은 접근번호 중 앱이 읽는 필드만 저장한다. 모델 입력은 익명 단백질 FASTA다. 실험 GO 정답표는 예측 파일의 해시를 기록 (`results/holdout/sealed.json`)한 뒤 생성한다. Pfam 모델은 기존 버전을 그대로 사용하므로 학습 자료에서 해당 종이나 동족 단백질을 배제하지는 않았다.
4. 동결한 로컬 Swiss-Prot DAT의 DR GO에서 기존 검증과 같은 실험 근거 코드 11종만 사용한다. 일치 조건은 해당 단백질의 GO ID 완전 일치다. 복원율은 일치 쌍 수를 모든 실험 GO 쌍 수로 나누므로 검색에 실패한 단백질도 포함한다. 일치율은 실험 GO가 하나 이상 있는 단백질의 제안 쌍 수를 분모로 쓴다. 미기록 항목의 실제 정오는 알 수 없다.
5. 주 지표는 복수 근거 일치율에서 단일 출처 일치율을 뺀 값이다. 실험 GO 보유 단백질을 종 안에서 원래 개수만큼 복원 추출한다. 같은 단백질에 연결된 모든 제안은 함께 이동한다. 난수 501로 5,000회 반복해 양쪽 분모가 있는 반복의 2.5 및 97.5 백분위수를 보고한다. 종별 표본은 고정되므로 새 종 선택에 따른 불확실성은 이 구간에 포함되지 않는다.
6. 부 지표로 같은 GO 분야에 기록이 있을 때의 일치율, 종별 결과, 종별 차이의 단순평균, 한 종씩 생략한 차이, 포유류 제외 결과, PANNZER2 정렬 조건과 DiamondScore 구간을 본다. 이전 버전 분류는 원래 지지 수와 검토 사유에서 재구성했다. 재구성 함수가 과거 주 표본 81,058개와 보조 표본 7,385개의 기존 분류를 모두 재현하는지 대조했다.

## 실행 방법

기존 [12종 실험](EXPANDED.md)과 [고정 D 비교](FIXED_TOP.md)의 파일과 캐시가 있는 개발 환경을 사용한다. 기존 결과를 보존하기 위해 새 검증 폴더에 기록하며 최초 고정 파일은 덮어쓰지 않는다. 원본과 동일한 경로와 DB, 버전이 있어야 해시를 검증할 수 있다. Python은 검증용 assert가 작동하는 일반 모드로 실행한다.

    python -m validation.holdout_lock
    python -m validation.holdout_survey
    python -m validation.holdout_sample plan sample pfam
    python -m validation.holdout_db
    python -m validation.holdout_predict
    python -m validation.holdout_evaluate
    python -m validation.holdout_check
    python -m validation.holdout_report

Pfam은 최대 1,200개씩 7개 묶음에서 앱과 동일한 gathering 조건으로 실행한다. 검색과 Pfam은 서로 독립적으로 실행 가능하며, 둘이 모두 끝나고 입력 해시와 서열이 일치해야 분류를 계산한다. 개별 예측은 results/holdout/predictions에 보관한다. 검증 대상은 GO 근거 평가이며 GFF3 좌표와 속성 연결은 이 실험의 측정 항목에 포함하지 않았다.


## 결과 파일

- 대화형 보고서 (`results/holdout/report.html`)에서 전체·포유류·포유류 제외·개별 종을 선택해 판정 분모와 일치 수를 확인할 수 있다.
- 종별 요약 (`results/holdout/summary.tsv`), 판정별 결과 (`results/holdout/tiers.tsv`), 보조 분석 (`results/holdout/diagnostics.tsv`), 한 종씩 제외 (`results/holdout/contrast.tsv`), 사후 표본 영향 분석 (`results/holdout/exploratory.tsv`)을 나눠 기록했다.
- 단백질별 정답과 예측 (`results/holdout/cases.tsv`), GO별 판정 (`results/holdout/predictions/go_scores.tsv`), 분석 설정 (`results/holdout/predictions/analysis.json`)을 연결할 때는 익명 query를 사용한다. 예측 결과에는 수동 채택을 실행하지 않아 accepted는 0이다.
- 검증 이력 (`results/holdout/evaluation.json`)은 사전 계획에 따른 평가의 해시를 기록한다. 예측을 확인한 뒤 종별 구간과 단백질 하나씩을 뺀 범위도 탐색적으로 계산했다. 붉은빵곰팡이처럼 일부 범주에 소수 단백질만 있는 경우 재표집 중 분모가 없는 반복은 제외하고 valid_draws에 유효 반복 수를 남겼다.

보고서의 해석 문단은 이 실행의 고정 결과를 요약한 파일이다. 실행 환경을 복제할 때는 원본의 results/holdout/interpretation.html을 같은 위치에 복사해 둔다. 보고서 생성기는 평가 후 저장한 TSV 해시를 점검한다. 생성된 report.html은 단독으로 오프라인에서 열 수 있다.
