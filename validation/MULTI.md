# 네 모델 생물의 GO 주석 복원 비교

이 검증은 AnnoStudio 엔진을 로컬 CPU로 실행한다. 프로그램의 수락 규칙은 바꾸지 않는다. 원본 GFF3에 GO가 기재된 방식이 종에 따라 달라 네 종 모두 같은 형식의 Gene Ontology GAF 파일로 평가한다. 따라서 이전 효모 전체 검증과 수치의 분모가 다르다.

## 입력 파일

각 NCBI 폴더의 md5checksums.txt, genomic.gff.gz, protein.faa.gz 파일을 아래 위치에 둔다. 파일 이름은 NCBI 원본을 유지한다.

|생물|RefSeq 어셈블리|validation 내 경로|GAF 코드|CDS 식별자|
|---|---|---|---|---|
|출아효모|[R64](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64/)|source|YEAST|SGD|
|애기장대|[TAIR10.1](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/735/GCF_000001735.4_TAIR10.1/)|species/plant|ARATH|TAIR|
|예쁜꼬마선충|[WBcel235](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/002/985/GCF_000002985.6_WBcel235/)|species/worm|CAEEL|WormBase|
|초파리|[Release 6](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/GCF_000001215.4_Release_6_plus_ISO1_MT/)|species/fly|DROME|FLYBASE의 FBgn|

[Gene Ontology Consortium의 모델 생물 주석](https://current.geneontology.org/annotations/gaf/) 중 각 코드에 -mod.gaf.gz를 붙인 파일을 species 폴더에 둔다. 사용한 GAF 생성일은 2026-08-04이며 실제 SHA-256을 결과 폴더에 남긴다. UniProtKB/Swiss-Prot 2026_04와 Pfam-A 39.0은 [효모 검증](README.md)과 같은 로컬 파일을 사용한다.

## 검증 절차

1. 단백질과 CDS, mRNA, gene의 관계를 추적할 수 있고 CDS에서 해당 종의 유전자 식별자가 한 개로 확정되는 항목을 사용한다. 같은 유전자에서 가장 긴 단백질을 택하고 동률은 단백질 ID 순으로 결정한다. 유전자 ID 앞에 42|를 붙인 문자열의 SHA-256 순으로 종마다 1,000개를 선택한다. GO 존재 여부와 검색 결과는 선정에 쓰지 않는다.
2. 대표 전사체의 gene, mRNA, CDS만 보존한다. 기능 설명과 원래 ID를 지우고 ID, Parent, protein_id를 다시 부여한다. 염색체명은 종별 접두어로 구분한다. 실제 연구용 유전체를 대체할 수 없는 검증용 부분집합이다.
3. 검색 DB에서 네 종의 종명·분류 ID·UniProt 종 코드에 해당하는 항목을 동시에 빼고, 다른 생물에서도 표본과 전체 서열이 같은 항목을 뺀다. 이 처리는 Pfam 모델의 학습 자료나 근연종까지 제거하지 않는다. Swiss-Prot과 GO 자료에는 공통 출처가 있을 수 있다.
4. 앱 엔진으로 DIAMOND blastp sensitive, E-value 1e-5, 최상위 한 건을 검색하고 해당 단백질의 UniProt DAT에서 GO를 가져온다. 같은 입력으로 PyHMMER의 Pfam gathering 기준을 적용한다. 검색된 단백질의 DAT에 등록된 Pfam ID 집합과 질의의 검출 집합을 비교한다. 순서, 반복 수, 경계는 평가하지 않는다. 한쪽 기록이 없으면 비교 불가로 둔다.
5. GAF에서 같은 종의 단백질에 연결된 [실험 근거 코드](https://geneontology.org/docs/guide-go-evidence-codes/) EXP, IDA, IPI, IMP, IGI, IEP, HTP, HDA, HMP, HGI, HEP만 쓰고 NOT은 제외한다. 유전자별 GO ID를 중복 제거하고 상위 용어 확장 없이 같은 ID만 인정한다. 이 평가는 유전자 단위이며 isoform별 기능이나 산물명의 정확도는 측정하지 않는다.
6. 모든 후보를 수락한 검증용 사본으로 GFF3 내보내기를 시험한다. 이전 구조 열과 속성을 대조하고 mRNA마다 product, Ontology_term, Dbxref가 분석값과 일치하는지 검사한다. 원본 파일은 수정하지 않는다.

## 재실행

앱 개발 환경에서 프로젝트 루트를 기준으로 다음 두 검증 모듈을 순서대로 실행한다. 사용자용 GUI와 분리된 개발 검증 절차다.

    python -m validation.multi
    python -m validation.policy

결과는 validation/results/multi에 저장된다. overview.tsv는 표본 요약, policies.tsv는 후보 규칙별 결과, cases.tsv는 유전자별 근거다. 개별 분석 실행 정보는 diamond-run.json과 pfam-run.json에 기록한다. 출처 파일 해시는 sources.json, gaf-sha256.json과 실행 정보에 보관한다.
