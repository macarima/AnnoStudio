# 출아효모 S288C 기능 주석 복원 검증

이 폴더는 AnnoStudio 0.1.1의 로컬 검증 자료다. 실제 앱의 anno.engine.analyze와 export 함수를 호출했다. 테스트에 필요한 FASTA·GFF3는 모두 공개 자료다. 검증 스크립트는 입력 파일을 외부에 보내지 않는다.

## 데이터

- [NCBI RefSeq GCF_000146045.2 R64](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64/)의 genomic.gff.gz와 protein.faa.gz. 헤더의 주석 릴리스는 SGD R64-5-1. source 폴더의 md5checksums.txt로 두 파일 모두 확인한다.
- [UniProtKB/Swiss-Prot](https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/) 2026_04의 uniprot_sprot.fasta.gz 및 uniprot_sprot.dat.gz. UniProt Consortium, CC BY 4.0. 데이터에서 검증용 부분 집합과 매핑을 추출했다.
- [Pfam-A](https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/) 39.0의 Pfam-A.hmm.gz. DB 파일은 AnnoStudio/local-db, 버전·배포 체크섬은 local-db/metadata에 저장했다. 배포처의 current_release 링크는 바뀔 수 있다. 재현할 때 로컬 해시와 릴리스를 사용한다.

## 실험 설계

1. prepare.py는 원본 GFF3를 건드리지 않고 masked/structures.gff3를 만든다. 기능명, 주석, 실험 근거, 상호참조, 유전자명 등은 제거한다. ID와 Parent에는 순번을 부여해 관계를 유지한다. protein_id와 FASTA 헤더는 동일한 Q 번호로 바꾸고 설명은 버린다. answer-key.json과 structure-key.json은 채점에만 사용한다. 원본의 서로 다른 CDS 조각은 protein_id별로 합치고 GO 번호를 중복 제거한다.
2. 동일 단백질의 여러 복사본도 각각 한 건으로 센다. 입력 단백질은 6,021개, 고유 서열은 5,957개다. 단백질 FASTA가 없는 특징은 채점에서 제외한다.
3. 전체 Swiss-Prot와 대조용 Swiss-Prot를 각각 검색한다. 대조군에서 OS 종명이 Saccharomyces cerevisiae인 항목, OX 4932·559292 및 _YEAST 항목, 그 외 입력과 전체 서열이 같은 항목을 제외한다. Pfam 모델은 그대로 두고 검색으로 전달된 기능명과 GO만 두 조건에서 비교한다. 동일 종 검색 제외가 모델 학습 데이터나 근연종까지 제거하지는 않는다.
4. DIAMOND 2.2.9 blastp의 상위 1개 결과와 DAT의 명시적 GO를 쓴다. CPU 스레드는 6개다. 모델 예측을 자동으로 전부 수락하는 동작은 검증용 사본에만 적용한다. Pfam은 PyHMMER 0.12.3의 gathering 기준을 사용한다.
5. 원본 CDS의 product 문자열을 대소문자까지 비교하고, 별도로 유니코드 NFKC 정규화, 대소문자 통합과 구두점·공백 단순화 후 비교한다. 동의어 일치 여부는 판정하지 않는다. GO는 원본 CDS experiment에 적힌 GO와 직접 교집합을 구한다. 원본에 없는 추가 예측은 정오를 판정하지 않는다.
6. 원본에 Pfam 속성이 없으므로 GFF3의 SGD 식별자와 Swiss-Prot S288C의 SGD 교차참조가 일대일인 기록에서 Pfam 번호를 조회한다. 평가 대상은 기존 Pfam이 하나 이상인 단백질이다. 도메인 종류만 비교하며 개수와 경계는 평가하지 않는다. GFF3와 UniProt이 근거를 공유할 수 있어 독립적인 생물학적 정확도 측정으로 해석하지 않는다.
7. 출력 GFF3의 전체 행 수·첫 8열·마스킹된 ID 및 관계, 변경 대상과 표의 제품명·GO·Pfam·hit 대응을 검사한다. 원본 파일은 SHA-256으로 재확인한다. 산출물은 익명화된 검증용이며 실제 연구 데이터에 덮어쓰지 않는다.

## GUI에서 확인

단백질 FASTA에 masked/queries.faa, GFF3에 masked/structures.gff3, 참조 DB에 local-db/uniprot_sprot.fasta.gz, 기능 매핑에 local-db/uniprot_sprot.dat.gz, Pfam에 local-db/Pfam-A.hmm.gz를 선택한다. 앱의 수동 검토 기본값은 미채택이다. 제외 실험의 참조 DB는 validation/cache/non_s_cerevisiae.faa.gz다.

## 개발자 재현

프로젝트 루트의 Python 가상환경에서 실행한다. 검증 도구의 RSS 단위는 macOS에서 바이트다. 다른 운영체제에서 측정할 때는 resource 모듈 호환성을 확인한다.

```
python -m validation.prepare
python -m validation.run control
python -m validation.run all
python -m validation.run held
python -m validation.run held_go
python -m validation.run end_to_end
python -m validation.compare xref
python -m validation.audit_dat
python -m validation.compare
python -m validation.report
python -m validation.check
```

분리 실행 시 end_to_end 대신 pfam과 all_go를 개별 실행한다. compare에서 익명 단백질 ID로 두 결과를 합쳐 앱의 export를 호출한다. _go는 동일 입력의 검색 결과가 있으면 캐시를 사용하고 DAT를 새로 읽는다. 첫 검색의 시간을 재측정할 때는 별도 빈 캐시 경로를 사용한다. report.html은 로컬에서 열 수 있고 외부 요청이 없다.
