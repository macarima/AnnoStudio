[English](README.md) · **한국어**

# AnnoStudio 0.7.0 · Preview 3

> [!IMPORTANT]
> **현재 개발 중이며 프리뷰만 공개하고 있습니다.** 정식 버전은 아직 출시되지 않았습니다. 기능과 파일 형식은 변경될 수 있습니다.

[macOS · Apple Silicon](https://github.com/macarima/AnnoStudio/releases/download/v0.7.0-preview.3/AnnoStudio-0.7.0-preview3-macOS-arm64.zip) · [Windows · x64](https://github.com/macarima/AnnoStudio/releases/download/v0.7.0-preview.3/AnnoStudio-0.7.0-preview3-windows-x64.zip) · [릴리즈 노트와 체크섬](https://github.com/macarima/AnnoStudio/releases/tag/v0.7.0-preview.3)

AnnoStudio는 단백질 FASTA에서 기능 후보를 찾고 사용자가 채택한 주석을 새 GFF3에 기록하는 데스크톱 앱입니다.

기본 분석인 **[최상위 히트 + GO 근거 평가](#evidence)**는 서열 검색에서 가장 높은 순위에 오른 참조 단백질의 기능명과 Gene Ontology(GO) 용어를 유지합니다. 다른 단백질과 Pfam 도메인이 각 GO 용어를 얼마나 뒷받침하는지 보여 주어, 먼저 검토할 항목을 찾을 수 있습니다.

[전체 흐름](#workflow) · [설치](#install) · [예제로 시작하기](#demo) · [데이터베이스](#databases) · [GO 분석](#go) · [그림과 표](#figures) · [개발자 안내](#build) · [인용 방법](#cite) · [라이선스](#license)

<a id="workflow"></a>
## 전체 분석 흐름

![단백질 FASTA와 선택적 GFF3 입력, 로컬 검색 또는 외부 결과 불러오기, GO 근거 평가, 선택적 InterProScan 병합, 주석 검토와 GO 분석, 결과 저장](docs/images/workflow-ko.png)

**그림 1.** 기본 분석 과정입니다. 보라색 점선은 선택 입력입니다. 기존 주석 표를 원본 FASTA와 함께 열면 검색을 건너뛸 수 있습니다. 외부 InterProScan XML에서 GO를 병합하는 단계는 선택 사항입니다.

[고해상도 PNG](docs/images/workflow-ko.png) · [편집용 SVG](docs/images/workflow-ko.svg) · [인쇄용 PDF](docs/images/workflow-ko.pdf)

<a id="evidence"></a>
## 최상위 히트 + GO 근거 평가

Preview 3의 **GO 설정**에서 `D · Top 1 + GO별 근거 평가`로 표시되는 기본 옵션입니다. 기존 검증 자료에서는 같은 방식을 **D**로 표기합니다.

1. **주석 후보를 정합니다.** 최상위 히트의 기능명과 GO 용어를 가져옵니다. 최상위 히트가 없으면 보조 검색 결과로 주석을 채우지 않습니다.
2. **용어별 근거를 확인합니다.** 같은 GO 부문에서 비교 가능한 다른 분류군(TaxID)의 직접 일치와 하위 용어를 통한 지지를 구분합니다. PyHMMER가 검출한 Pfam 도메인, Pfam2GO 연결, 정렬 범위와 주석 출처도 확인합니다.
3. **검토할 항목을 표시합니다.** 근거 평가로 GO를 자동 추가하거나 삭제하지 않습니다. 사용자가 별도로 InterProScan 결과를 병합하면 GO 목록이 달라질 수 있습니다.

예를 들어 한 단백질에 같은 GO 부문의 두 용어가 있다고 가정해 보겠습니다. 비교할 수 있는 다른 분류군은 네 개이고, 정렬이나 근거 코드에는 문제가 없습니다.

| 최상위 히트의 GO 용어 | 확인한 근거 | 화면 표시 |
|---|---|---|
| 첫 번째 용어 | 네 분류군 중 두 곳에서 직접 일치하며 최상위 히트의 해당 주석에 실험 근거도 있음 | **복수 근거** |
| 두 번째 용어 | 네 분류군 모두 해당 용어나 그 하위 용어를 지지하지 않음 | **검토 필요** |

두 용어 모두 후보에 남습니다. **검토 필요**는 먼저 확인하라는 표시입니다. 비교할 분류군과 추가 근거가 모두 없으면 **비교 자료 없음**으로 구분합니다. 각 분류와 점수는 정답 확률을 나타내지 않습니다.

[판정 기준과 문헌](validation/FIXED_TOP.md) · [12종 근거 평가](validation/results/refined/report.md)

<a id="install"></a>
## 설치

위에서 운영체제에 맞는 ZIP을 받아 전체를 풀어 주세요. Python을 별도로 설치할 필요가 없습니다. 전체 참조 DB는 앱에서 선택해 받습니다.

| 플랫폼 | 실행 파일 | 확인한 환경 |
|---|---|---|
| macOS · Apple Silicon | `AnnoStudio.app` | Apple Silicon Mac, 임시 서명, Apple 공증 없음 |
| Windows x64 | `AnnoStudio/AnnoStudio.exe`와 같은 폴더에 `_internal` 유지 | Windows 11 x64 실기, 배포 서명 없음, WSL 불필요 |

두 환경에서 BLAST+와 DIAMOND를 실제 참조 DB와 소규모 예제로 검증했습니다. Windows에서는 한글과 공백이 들어간 경로를 시험했고, 짧은 경로를 사용할 수 없는 경우는 Windows API 응답을 모의했습니다. Intel Mac은 검증하지 않았습니다.

### 소스에서 직접 빌드하기

프리뷰 빌드에는 macOS에서 Python 3.13, Windows에서 Python 3.12를 사용했습니다.

macOS에서는 터미널에서 다음 명령을 실행합니다.

```sh
git clone --branch v0.7.0-preview.3 https://github.com/macarima/AnnoStudio.git
cd AnnoStudio
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python tools/build.py --distpath dist/0.7.0
```

Windows x64에서는 PowerShell에서 다음 명령을 실행합니다.

```powershell
git clone --branch v0.7.0-preview.3 https://github.com/macarima/AnnoStudio.git
Set-Location AnnoStudio
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe tools/windows_preview.py
```

처음 빌드할 때 공식 DIAMOND 실행 파일이 없으면 자동으로 다운로드한 뒤 SHA-256을 확인합니다. NCBI BLAST+는 선택 사항입니다. macOS 앱에는 개발자 ID 서명이나 Apple 공증을 적용하지 않았습니다.

<a id="demo"></a>
## 예제로 시작하기

왼쪽 위 **EN / 한국어** 버튼을 누르면 분석 중에도 현재 창에서 바로 언어가 바뀝니다. 입력 파일, 검색어, 필터, 선택 행, 편집 및 채택 상태가 유지되며 다음 실행에도 마지막으로 선택한 언어를 사용합니다.

직접 빌드했다면 macOS에서는 `dist/0.7.0/AnnoStudio.app`, Windows에서는 `dist/0.7.0/windows/AnnoStudio/AnnoStudio.exe`를 엽니다. 예제에는 실제 생물학적 의미가 없는 합성 서열과 시연용 GO가 들어 있습니다.

1. **예제 불러오기**와 **분석 시작**을 차례로 누릅니다. 분석할 때 네트워크 연결이나 계정이 필요 없습니다.
2. 예제에서 `PROT_A`와 `PROT_B`는 검색 결과가 있고 전사체에 연결됩니다. `PROT_C`는 검색 결과가 없습니다. `PROT_D`는 검색되지만 GFF3에 연결되지 않습니다.
3. **연결 성공**으로 필터링하고 **보이는 후보 채택**을 누르면 A와 B가 선택됩니다. 기능명을 더블클릭해 수정하면 다시 채택해야 합니다.
4. **GFF3 변경 미리보기**에서 첫 50개 대상 행의 9열을 확인합니다. **결과 저장**에서 상위 폴더를 고르면 새 폴더를 만들고 파일 관리자로 엽니다.

![합성 단백질 네 개 중 두 개를 GFF3에 기록하도록 채택한 한국어 검토 화면](docs/images/review-ko.png)

### Windows에서 기존 DB 사용하기

Mac에서 이미 받은 DB는 `AnnoStudio-library` 폴더 전체를 복사한 뒤 **DB 관리 → 폴더 변경**에서 그 상위 폴더를 선택하고 **무결성 검사 → 적용**을 누릅니다. 검색 색인은 Windows에서 새로 만듭니다.

BLAST+ 색인 생성 중 짧은 경로를 사용할 수 없고 경로에 공백이 있으면 AnnoStudio가 별도 임시 폴더를 사용합니다. 공백이 없는 임시 폴더를 찾을 수 없다는 오류가 뜨면 쓰기 가능한 공백 없는 위치를 `TEMP`로 지정하세요.

<a id="databases"></a>
## 데이터베이스 설치와 업데이트

**DB 관리**에서 필요한 파일을 선택하세요. 앱 시작, 세트 전환, 무결성 검사, 분석에는 인터넷이 필요하지 않습니다. **버전 확인**과 **선택 설치 / 업데이트**를 직접 누를 때만 공식 서버에 연결합니다. 입력 단백질과 GFF3, 분석 결과는 전송하지 않습니다.

1. **저장 위치**를 확인합니다. 처음 열 때 앱 옆의 `local-db` 또는 소스 트리의 `local-db`에 준비된 설치 세트가 있으면 표시합니다. 이 경우 **적용**만 누르세요. 다른 위치는 **폴더 변경**으로 `AnnoStudio-library`를 담고 있는 상위 폴더를 선택합니다. 폴더를 바꿔도 기존 파일은 이동하지 않습니다.
2. 새로 설치하려면 자료를 선택하고 **버전 확인**을 누릅니다. 공식 배포 버전, 파일 크기, 여유 공간을 확인한 뒤 **선택 설치 / 업데이트**를 누릅니다. 버전 확인을 생략해도 설치할 때 조회합니다. 같은 창에서 조회한 배포 정보는 최대 10분간 재사용합니다. **취소** 후 같은 위치에서 다시 설치하면 서버가 지원하는 범위에서 이어받습니다.
3. 설치를 마치면 **적용**을 누릅니다. 다섯 파일을 모두 적용하면 **최상위 히트 + GO 근거 평가**가 선택됩니다. 부분 세트는 최상위 1개로 전환됩니다. 서열 검색에는 참조 단백질 또는 Pfam이 필요합니다. GO만 설치한 경우 기존 결과 열기에서 해당 GO Basic을 사용할 수 있습니다. 처음 검색할 때 색인은 별도로 생성됩니다.
4. **적용할 때 다음 실행의 기본 DB로 저장**을 선택하면 재시작 시 해당 세트를 다시 불러옵니다. **기본값 해제**는 이 자동 적용만 해제합니다. 실행 중인 분석 결과와 저장된 프로젝트는 바뀌지 않습니다.
5. 업데이트 시 선택하지 않은 자료는 기본적으로 기존 세트에서 유지됩니다. 버전별로 파일을 보관하므로 **설치 세트**에서 이전 구성을 다시 적용할 수 있습니다. **무결성 검사**에서 문제가 발견되면 같은 배포본을 다시 설치하세요. 서버가 이전 배포본을 더 이상 제공하지 않으면 원본 백업이 필요합니다. 앱은 예전 세트를 자동 삭제하지 않습니다.

| 공식 자료 | 파일 | Preview 3 검증 버전 |
|---|---|---|
| [UniProtKB/Swiss-Prot](https://www.uniprot.org/release-notes/downloads) | uniprot_sprot.fasta.gz 와 uniprot_sprot.dat.gz (항상 한 쌍) | 2026_04 |
| [Pfam](https://pfam-docs.readthedocs.io/en/latest/ftp-site.html) | Pfam-A.hmm.gz | 39.0 |
| [Gene Ontology](https://geneontology.org/docs/download-ontology/) | go-basic.obo | 2026-07-26 |
| [Pfam2GO](https://geneontology.org/docs/download-mappings/) | pfam2go | 2026-07-06 |

검증한 파일 합계는 약 1.38 GiB입니다. 색인, 추가 버전, 임시 파일을 위한 여유 공간을 확보하세요. 공식 파일명으로 저장된 로컬 파일이나 기존 입력 경로에서 검증할 수 있는 동일 파일을 찾으면 관리 폴더로 복사합니다. 원본은 보존됩니다. 별도 복사 없이 쓰려면 **직접 등록한 DB**에서 경로를 등록하세요.

Swiss-Prot 및 Pfam은 배포처의 MD5와 크기, GO 파일은 서버의 ETag, 크기, 버전과 형식을 확인합니다. 이 빌드에서 확인한 두 GO 파일은 SHA-256도 대조합니다. 다른 GO 릴리스의 첫 설치는 다운로드 후 SHA-256을 기록합니다. 모든 세트는 이후 검증과 분석에서 저장된 SHA-256을 대조합니다. 관리 파일을 사용한 분석의 `analysis.json`에는 사용한 자료의 버전, 출처, 체크섬이 기록됩니다. 다른 릴리스의 GO를 쓰면 내장 Generic GO Slim과 배포일이 다를 수 있습니다. 이 경우 GO Slim 비교 모드를 해제하세요.

<a id="figures"></a>
## 그림과 표

1. **예제 불러오기 → 분석 시작 → 그림 및 표**로 이동합니다. 기존 결과는 **기존 결과 열기**로 불러오고, 저장한 작업은 **프로젝트 열기**에서 복원합니다.
2. **주석 현황**, **서열 일치율**, **E-value**를 선택할 수 있습니다. 기본 방식 또는 C의 근거가 있으면 검토 대상 분포를, InterProScan을 병합하면 이전 GO와 XML의 GO 보유 여부를 비교할 수 있습니다. GO Slim과 GO enrichment는 각각 실행한 뒤 나타납니다.
3. **그림 저장**에서 SVG, PDF, PNG 또는 TIFF를 선택합니다. 제목, 언어, 글꼴, 팔레트, 폭, 투명 배경과 해상도를 조정할 수 있습니다. PNG·TIFF는 300, 600, 1,200 dpi를 지원하며 8천만 화소보다 크면 폭, 개수 또는 해상도를 줄여야 합니다. 긴 GO 용어는 그림에서 두 줄까지 표시하고 전체 용어는 표에 남깁니다.
4. **표 저장**은 XLSX, CSV, TSV 형식을 지원합니다. XLSX의 Results 시트에 조건을 만족하는 전체 표가, Figure 시트에는 그림에 표시한 행이 들어갑니다. **전체 단백질 주석 표**에는 별도 그림 없이 단백질별 주석을 기록합니다. GO Slim 또는 GO enrichment의 ID 목록 중 하나라도 32,767자를 넘으면 해당 표의 모든 ID를 Members 시트에 GO와 ID 한 쌍씩 저장합니다. Results와 Figure 시트의 members 열에서 참조할 시트 이름을 확인할 수 있습니다. 한 시트의 최대 행 수를 넘으면 다음 시트로 이어집니다. 다른 종류의 셀이 문자 제한을 초과하거나 ID에 쉼표가 있어 구분이 모호하면 TSV를 사용하세요.
5. 주석 현황 범주는 중복될 수 있고 분모는 전체 단백질입니다. 일치율과 E-value는 값이 있는 대표 hit만 집계합니다. 검토 화면의 검색 필터와 채택 여부로 모수를 바꾸지 않습니다. 출처 비교의 XML GO는 정리 전 원자료입니다. GO 부문 필터는 표시할 결과를 고르며 FDR을 재계산하지 않습니다. 농축 그림에서 점의 크기는 대상 집합의 보유 수 k, 가로 위치는 농축 배수이며 우측에 FDR을 표시합니다.

## 검색과 외부 파일

- **검색 설정**의 기본은 DIAMOND입니다. NCBI BLAST+를 선택하면 설치된 blastp를 자동으로 찾습니다. 자동 탐색에 실패하면 BLAST+ bin 폴더를 지정합니다. 단백질 참조 FASTA를 입력하면 makeblastdb로 색인을 생성하고 재사용합니다. 기존 .pin 또는 .pal 파일도 선택할 수 있습니다. word_size, threshold, window_size, matrix의 빈칸은 설치된 프로그램의 기본값을 따릅니다.
- **외부 BLASTp / DIAMOND**는 원본 FASTA와 BLAST XML outfmt 5 또는 탭으로 구분한 outfmt 6을 받습니다. gzip도 가능합니다. XML2, DAA 파일은 지원하지 않습니다. ID는 FASTA 헤더의 첫 단어입니다. XML은 ID와 길이, 정렬된 구간의 서열을 확인합니다. TSV에는 정렬 서열이 없으므로 동일한 FASTA인지 확인하세요. 결과에 없는 ID는 추정으로 채우지 않습니다. 일부만 분석한 결과와 미일치를 구별하려면 외부 검색의 완료 상태도 확인해야 합니다.
- 표준 12열은 `qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore` 순서입니다. 뒤에 `qlen slen` 또는 `qlen slen positive`를 추가할 수 있습니다. 12열과 14열은 **GO 설정 → 최상위 1개**로 분석합니다. 외부 TSV의 단백질명과 GO 연결에는 DAT 또는 TSV 매핑을 지정하세요. XML은 hit 설명을 읽을 수 있습니다.
- 외부 검색 결과와 로컬 BLAST+ 결과에서는 비트 점수가 높은 히트를 우선합니다. 동점이면 E-value가 작은 순으로, 이 값도 같으면 입력 순으로 선택합니다. XML은 각 hit의 첫 HSP를 사용합니다. 최상위 1개와 기본 근거 평가의 대표 히트 기준은 E-value ≤ 1e-5입니다. GO 점수나 근거를 계산하려면 양성 치환 수가 포함된 XML 또는 15열 TSV와 함께 DAT·Pfam·GO 자료가 필요합니다. 이때 보조 근거는 같은 검색 내 E-value ≤ 1e-3인 최대 20개 hit입니다. 기본 방식의 로컬 DIAMOND 보조 검색과 근거량이 다르므로 두 경로의 신뢰도 지표를 해석할 때 검색 조건을 확인하세요.
- **DB 관리 → 직접 등록한 DB**에서 기존 파일 경로를 이름과 릴리스별로 등록할 수 있습니다. 목록에서 제거해도 원본은 보존합니다.
- **FASTA 내보내기**는 말단 별표를 제거하고 중복 ID, 내부 종결 기호, 빈 서열을 검사합니다. 0을 선택하면 한 파일로, 양수이면 지정한 개수씩 나누어 저장합니다. `ids.tsv`에 ID, 파일명, 길이와 MD5를 기록합니다. 외부 InterProScan은 각 파일의 결과를 하나로 합친 XML 또는 전체 FASTA의 단일 XML로 가져오세요. 여러 XML의 순차 병합은 지원하지 않습니다.

## 프로젝트 저장과 복원

**프로젝트 저장**은 분석을 마친 시점의 단백질 FASTA, 선택한 GFF3, 별도 GO OBO, 주석, 근거, 수정·채택 상태, 검색 필터, 병합 전 상태와 GO 분석 결과를 `.annostudio` 파일에 담습니다. 문서에는 입력 파일 경로와 서열이 포함되므로 공유 전 확인하세요. 외부 검색 원본과 대형 참조 DB는 포함하지 않습니다. **프로젝트 열기**로 복원한 뒤 재검색할 때는 엔진과 DB를 다시 확인하세요. **결과 저장**은 분석용 파일을 별도로 내보냅니다. 작업 중단 지점에서 연산을 재개하거나 모든 편집 이력을 추적하는 기능은 아직 없습니다.


<a id="go"></a>
## GO 분석

이전 로컬 DB의 파일을 그대로 선택할 수 있습니다. GO 도구에는 Gene Ontology 2026-07-26과 Generic GO Slim이 포함되어 있습니다. [출처와 라이선스](licenses/SOURCES.txt)를 참고하세요.

1. **분석 시작**으로 새 후보를 만들거나 **기존 결과 열기**에서 원본 단백질 FASTA와 0.5.0의 `annotations.tsv` 또는 전체 프로젝트의 `.annot`를 선택합니다. GFF3는 선택 사항입니다. 다시 열 때 채택 여부와 신뢰도 점수는 복원되지 않습니다. FASTA만 열어도 XML을 추가할 수 있습니다.
2. **InterProScan XML**에서 외부에서 만든 InterProScan 5 단백질 결과 XML 또는 XML.gz를 선택합니다. GO를 추가하려면 XML에 GO 정보가 있어야 합니다. 기본값은 **기존 GO 보존 + IPR 추가**입니다. ID와 서열을 확인하고 미리보기에서 추가·삭제 수와 누락된 ID를 검토한 뒤 적용합니다. FASTA의 말단 별표는 비교에서 무시합니다. XML에 없는 단백질의 주석은 유지합니다. 변경된 후보는 다시 채택해야 합니다. 병합하면 이전 Slim과 검정 결과는 초기화됩니다. 기본 근거 평가는 병합 전 GO에만 적용됩니다.
3. **GO Slim**은 전체 후보의 GO를 상위 범주로 요약하며 원래 주석을 유지합니다. 기본 Generic 또는 별도 GO 집합을 선택합니다. 합성 예제에서는 먼저 `examples/synthetic.interpro.xml`을 병합해 보세요.
4. **GO enrichment**에 대상 ID를 한 줄에 하나씩 붙이거나 파일로 엽니다. 예제는 `examples/study.txt`입니다. 배경을 비우면 주석이 없는 단백질까지 전체 FASTA를 사용합니다. 실험에서는 [검출 또는 선택 가능했던 전체 집합](https://geneontology.org/docs/go-enrichment-analysis/)을 배경으로 지정하세요. 모든 대상은 배경 안에 있어야 합니다. 유전자 단위로 분석하려면 전체 단백질에 대해 헤더 없이 단백질 ID와 유전자 ID를 탭으로 구분한 매핑 파일을 지정하고 양쪽 목록 모두 유전자 ID를 사용합니다.
5. **결과 보기**에서 표를 다시 열 수 있습니다. **결과 저장**은 실행한 도구에 따라 `interpro.tsv`, `interpro_evidence.tsv`, `slim.tsv`, `slim_mapping.tsv`, `enrichment.tsv`, `enrichment_sets.tsv`, `go_settings.json`을 새 폴더에 기록합니다. 표의 분석 대상은 채택 여부와 무관하며 GFF3에는 채택되고 연결된 후보만 반영합니다.

### 검정 설정과 비교 모드

단측 Fisher 과대표현 검정에서 k/n은 대상, K/N은 대상을 포함한 전체 배경의 비율입니다. 기본적으로 전체 GO 부문에서 K가 1 이상인 항목을 검정하며 k가 0인 항목도 포함합니다. 모든 검정에 Benjamini–Hochberg 보정을 적용하고 FDR ≤ 0.05를 표시합니다. GO Slim 요약과 별개로 현재 전체 GO를 검정합니다.

기본 상위 GO 집계는 `is_a`와 `part_of`를 사용합니다. [GO 관계 해설](https://geneontology.org/docs/ontology-relations/)에서 설명하듯 조절하는 단백질이 조절 대상 과정에도 직접 참여한다고 해석할 수는 없습니다. OmicsBox 4.2.6 결과와 대조할 때만 병합의 **비교용**, Slim의 **Generic 비교 모드**, 검정의 **비교 모드**를 각각 선택하세요. 이 경우 조절 관계 3종을 추가로 따릅니다. 비교용 병합은 일부 기존 GO를 제거할 수 있습니다. OmicsBox 자체 프로젝트 파일은 앱에서 직접 열 수 없습니다.

## 사용자 데이터로 분석하기

- 단백질 FASTA는 필수입니다. 헤더의 첫 공백 전까지를 ID로 사용하며 중복 ID는 오류입니다. gzip을 지원합니다.
- 새로 서열 검색을 할 때는 로컬 참조 단백질 FASTA, DIAMOND .dmnd, Pfam-A HMM 중 적어도 하나가 필요합니다. 참조 서열과 Pfam은 함께 쓸 수 있습니다. 파일은 각 입력 칸으로 끌어 놓거나 … 버튼으로 선택합니다. 대형 DB는 앱에 포함되지 않습니다.
- 기능명과 GO를 연결할 때는 참조 단백질과 같은 버전의 Swiss-Prot .dat 또는 .dat.gz 파일을 선택합니다. 별도 TSV를 쓰려면 첫 행에 탭으로 나눈 id, product, go 열을 둡니다. go 열은 선택 사항입니다. sp|P12345|…의 경우 P12345로 연결합니다. FASTA만 있으면 설명을 읽고 .dmnd만 있으면 hit ID만 수집합니다.
- 기본 방식은 DIAMOND 2.2.9 blastp의 sensitive 모드에서 E-value 1e-5 이하 상위 대상 하나를 후보로 표시합니다. 별도 검색은 근거 확인에만 사용합니다. QCov는 해당 정렬이 차지하는 질의 구간의 비율입니다. GO의 NOT 관계 검증과 직교 유전자 판정은 지원하지 않습니다.
- PyHMMER는 Pfam-A HMM의 gathering 기준을 사용하며 Pfam 접근번호를 수집합니다. 도메인 좌표나 InterPro ID까지 변환하지는 않습니다.
- GFF3는 선택 사항입니다. mRNA/transcript와 CDS의 ID, protein_id, transcript_id를 정확히 비교하고 Parent를 따라갑니다. 전사체가 없으면 ID가 있는 CDS를 대상으로 할 수 있습니다. 모호한 다중 연결은 기록하지 않습니다. 전사체별 기능을 gene 전체로 전파하지 않습니다.

## GO별 점수 비교

1. 단백질 FASTA, 참조 단백질 DB, 해당 버전 Swiss-Prot DAT, Pfam-A를 입력합니다. 합성 예제는 기존 방식 전용입니다.
2. **GO 설정**의 기본값은 **최상위 히트 + GO 근거 평가**입니다. A, B, C와 기존 최상위 1개도 선택할 수 있습니다. 사용자 정의 기능 매핑 TSV나 일부 DB만 사용하는 경우에는 최상위 1개를 선택합니다. DAT 폴더에 `go-basic.obo`와 `pfam2go`가 있으면 경로가 자동으로 채워집니다. 다른 위치의 파일은 직접 지정할 수 있습니다.
3. C에서 입력 종의 NCBI TaxID를 입력하면 로컬 DAT의 분류 계통을 반영합니다. 한 번의 GUI 실행에는 한 종을 지정합니다. 혼합 표본이거나 해당 TaxID가 DAT에 없으면 비워 두어 계통 점수를 생략할 수 있습니다.
4. **분석 시작**을 누른 뒤 결과에서 단백질을 선택하고 **GO 근거 비교**를 누릅니다. A와 B는 두 점수를 함께 계산합니다. C는 대표 hit를 다시 선정합니다. 기본 방식은 원래 최상위 히트를 유지합니다. 두 방식 모두 다른 hit와 Pfam의 지지를 표시하고 **GO 검토 필요** 필터를 제공합니다.
5. 기본 방식의 **판정 기준과 문헌**에서 DiamondScore, Top 1 제외 점수, PANNZER2 정렬 조건과 자체 분류를 구분해 확인합니다. 비교 자료 없음은 상대 평가를 보류하는 표시입니다.
6. `go_scores.tsv`에서 GO별 근거를 확인합니다. C에서는 `hit_ranking.tsv`에 후보별 정렬 범위, 계통 정보와 선택 점수를 기록합니다. 기본 방식에서는 `support_hits.tsv`에 원래 Top 1과 보조 hit를 구분해 기록합니다. 검토 표시가 있는 GO도 전사체를 채택하면 저장됩니다. [A/B 판정 규칙](validation/POLICIES.md), [C 판정 규칙](validation/REPRESENTATIVE.md), [최상위 히트의 GO 근거 평가 기준](validation/FIXED_TOP.md)을 참조하세요.

## 저장과 다시 실행

- annotated.gff3는 GFF3를 입력했을 때만 만듭니다. 좌표, ID와 기존 속성을 유지합니다. product가 이미 있을 때 다른 후보는 annostudio_product에 추가합니다. GO와 Pfam·InterPro는 Ontology_term과 Dbxref에 중복을 제거하고 병합합니다. 기존 사용자 정의 속성은 덮어쓰지 않습니다.
- annotations.tsv에는 채택 여부와 무관하게 모든 후보가 들어갑니다. analysis.json에는 파일 경로, 해시, 분석 옵션과 버전이 포함됩니다. 전달 전 로컬 경로를 확인하세요.
- GFF3는 동일한 참조 게놈이 있는 JBrowse 2에서 일반 트랙으로 열 수 있도록 작성합니다. 향후 지원 범위는 2단계인 BGZF, Tabix, FASTA 색인 및 config.json 내보내기까지입니다. 현재는 일반 GFF3를 제공하며 JBrowse 2 내장과 로컬 웹 서버는 계획에 포함하지 않습니다.
- 운영체제별 앱 캐시 폴더의 search에 참조 색인과 완료된 DIAMOND 결과를 저장합니다. 같은 파일로 다시 실행하면 일치하는 캐시를 재사용합니다. 연산 중간 지점 재개와 자동 삭제는 아직 지원하지 않습니다.
- 앱 RAM은 GUI 프로세스만 표시합니다. DIAMOND 자식 프로세스 메모리는 포함하지 않습니다. 대용량 파일 전처리와 HMM 검색 중에는 취소가 지연될 수 있습니다.

<a id="build"></a>
## 개발자 안내

공개한 Windows ZIP은 Windows에서 직접 빌드했습니다. 별도의 실험용 **Windows 휴대용 ZIP**은 Python 3.13, requirements.txt의 개발 환경과 LLVM 도구 clang, lld-link, llvm-dlltool, llvm-rc, llvm-cvtres가 있는 Mac에서 `python tools/win64/portable.py`로 생성합니다. 프로젝트에 고정된 공식 배포 URL과 SHA-256은 `tools/win64/packages.json`에 있습니다. 결과물은 `dist/0.7.0/windows`에 기록됩니다. 앱을 실행하는 Windows PC에는 빌드 도구가 필요하지 않습니다. Windows에서 `ANNOSTUDIO_SELF_TEST=1` 환경 변수를 프로세스에만 설정해 실행하면 자체 검사를 수행합니다. 로그는 `%TEMP%/AnnoStudio-self-test.log`에 기록되고 예외 정보는 `%TEMP%/AnnoStudio-startup.log`에 기록됩니다.

`requirements.txt` 설치 후 `python tools/build.py`로 해당 OS에서 빌드합니다. 엔진이 없으면 빌드 시 공식 DIAMOND 2.2.9 배포본을 내려받고 체크섬을 대조합니다. Windows에서 Eukgene의 한글 경로 패치를 적용한 diamond.exe를 쓰려면 해당 빌드를 engines 폴더에 두고 패키징합니다.

- `python -m unittest discover -v`
- `QT_QPA_PLATFORM=offscreen python -m tests.gui`
- `ANNOSTUDIO_SELF_TEST=1 dist/0.7.0/AnnoStudio.app/Contents/MacOS/AnnoStudio`

Windows x64에서 의존성을 설치한 후 `python tools/windows_preview.py`를 실행하면 빌드, 테스트, ZIP 및 SHA-256 생성을 순차 진행합니다.

<a id="cite"></a>
## 인용 방법

연구에 사용한 버전을 인용해 주세요. Preview 3를 사용하셨다면 [CITATION.cff](CITATION.cff) 또는 아래 서지 정보를 이용하시면 됩니다.

> Kim, H.-S. (2026). *AnnoStudio* (Version 0.7.0 Preview 3) [Computer software]. GitHub. https://github.com/macarima/AnnoStudio/releases/tag/v0.7.0-preview.3

<a id="license"></a>
## 라이선스

Copyright © 2026 Hui-Su Kim (macarima). 0.7.0 Preview 3를 포함한 AnnoStudio 자체 코드에는 [GNU 일반 공중 사용 허가서 제3판 또는 그 이후 버전](LICENSE)(`GPL-3.0-or-later`)을 적용합니다.

외부 프로그램과 데이터에는 각각의 라이선스가 적용됩니다. 구성 요소별 라이선스와 Eukgene에서 가져온 FASTA 처리 및 DIAMOND 출력 형식의 출처는 [출처 및 고지](licenses/SOURCES.txt)에서 확인하실 수 있습니다.

[English](README.md) · **한국어**
