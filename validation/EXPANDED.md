# 12종 비교 검증 절차

[네 종의 검증 절차](MULTI.md)에 여덟 종을 추가했다. 기존 효모·애기장대·선충·초파리의 입력과 Pfam 결과는 해시와 전사체 대응을 확인해 재사용했다. DIAMOND는 12종 모두 새로 검색했다.

## 공개 자료

[NCBI RefSeq 어셈블리](https://www.ncbi.nlm.nih.gov/datasets/genome/)별 protein.faa.gz, genomic.gff.gz, md5checksums.txt를 species 아래 코드별 폴더에 둔다. 실험 근거 자료는 [Gene Ontology Consortium](https://current.geneontology.org/annotations/gaf/)의 해당 코드별 GAF다. 입력 파일명 및 해시는 results/expanded 안의 sources.json과 gaf-sha256.json에 보관한다.

|코드|대상|RefSeq|GAF|연결 방식|
|---|---|---|---|---|
|DANRE|제브라피시|GCF_000002035.6|mod|ZFIN|
|DICDI|세포성 점균|GCF_000004695.1|mod|dictyBase|
|SCHPO|분열효모|GCF_000002945.2|mod|PomBase|
|DAPPU|물벼룩|GCF_021134715.1|uniprot|고유 서열|
|NEMVE|말미잘|GCF_932526225.1|uniprot|고유 서열|
|STRPU|성게|GCF_000002235.5|uniprot|고유 서열|
|CHLRE|녹조류|GCF_000002595.2|uniprot|고유 서열|
|ORYSJ|벼|GCF_001433935.1|uniprot|고유 서열|

- 각 종의 단백질과 CDS, 전사체, 유전자 연결이 확정되고 교차참조가 명확한 유전자에서 가장 긴 단백질을 택했다. 유전자 ID 앞에 42|를 붙인 문자열의 SHA-256으로 순서를 고정한 후 처음 1,000개씩 골랐다. GO 보유 여부를 표본 추출에 쓰지 않았다. 하나의 어셈블리당 한 표본을 뽑은 결과다.
- mod 자료는 유전자 식별자로 대조했다. uniprot 자료는 NCBI GeneID로 표본을 뽑고 실험 GO가 있는 UniProt 단백질과 전체 서열이 같으며 해당 종의 RefSeq FASTA와 실험 GO 단백질 집합 양쪽에서 각각 한 번만 나오는 경우에만 연결했다. 미연결에는 실제 미주석과 버전·isoform 차이가 섞일 수 있다.
- [실험 근거 코드](https://geneontology.org/docs/guide-go-evidence-codes/)와 GO ID 비교 방식은 이전과 같다. GO ID가 같아야 복원으로 센다. 실험 GO에 없는 예측의 정오를 판단하지 않는다. 세부 용어와 상위 용어 간의 부분 일치는 인정하지 않는다.
- Swiss-Prot 2026_04에서 12종의 항목을 한꺼번에 제거하고 남은 단백질 중 표본과 전체 서열이 동일한 항목도 제거했다. UniProt DAT의 OC 계통과 OX 분류 번호를 이용해 같은 속 및 과에 해당하는 단백질 항목 수를 셌다. 과의 범위와 진화적 거리는 분류군마다 달라서 동등한 생물학적 거리 척도가 아니다. 같은 과의 기록이 없어도 더 넓은 계통에서 보존된 서열을 찾을 수 있다.
- Pfam-A 39.0은 같은 모델과 gathering 기준으로 4,000개씩 세 묶음을 처리했다. Pfam의 학습 데이터에서 해당 종을 제거하지 않았다. 검색과 평가는 로컬 CPU에서 실행했다.
- 별도 검증은 uniprot GAF 다섯 종에서 실험 GO가 있는 단백질을 모아 익명화한 후, 공통 검색 DB에 동일 서열이 남아 있는 질의를 제외했다. 이 표본은 GO가 확인된 단백질로 편중되어 있다. 단백질 접근번호 단위로 분석했고 원래 12,000개 표본과 중복될 수 있다. 두 표본의 수치를 합산하지 않는다.
- 규칙과 필터는 모두 AnnoStudio의 최상위 DIAMOND 결과를 재분류한 것이다. 별도 [Blast2GO 문서 검토](BLAST2GO.md)를 수행했다. Blast2GO의 다중 hit 기반 GO 채점과 같은 실험으로 볼 수 없다.

## 실행 순서

개발 환경에서 validation.multi의 기존 결과가 있는 상태로 아래 모듈을 실행한다. exp_sequences만 공개 GAF에 기재된 접근번호로 [UniProt](https://rest.uniprot.org/)에서 단백질을 받으며 로컬에 있으면 재사용한다.

    python -m validation.exp_sequences
    python -m validation.lineages
    python -m validation.expanded 1
    python -m validation.expanded 2
    python -m validation.expanded diamond
    python -m validation.expanded score
    python -m validation.extra_go
    python -m validation.filters
    python -m validation.expanded_report

검증용 GFF3는 기능 정보를 지우고 원본 구조를 발췌한 사본이다. 내보내기 시험에서 모든 제안을 수락해 구조 열, 기존 속성, 전사체별 GO, 산물명 및 Pfam ID를 분석 결과와 대조한다. 실제 GUI의 기본 수락 설정에는 영향을 주지 않는다.
