# System and setup

*The compounds, the receptor, the software, and the structural waters.*

Merged 2026-12-24 from `01_eda_summary.md`, `02_receptor_prep_and_em.md`, `04_gromacs2025_dualff_and_pilot_md.md`, `09_crystal_waters.md`; content unchanged.

1. eda summary
2. receptor prep and em
3. gromacs2025 dualff and pilot md
4. crystal waters

---

## Alchemistry 2027 Antiviral Blind Challenge — 초기 EDA 요약

- **대상 표적**: Dengue-2 (DENV-2) NS2B-NS3 protease
- **입력 데이터**:
  - `data/raw/alchemistry-2027-challenge_TEST_BLINDED.csv`
  - `data/raw/alchemistry-2027-challenge_reference_complex.pdb`
- **분석 스크립트 / 산출물**:
  - `scripts/00_download_data.py`, `scripts/01_eda.py`
  - `outputs/compounds_eda.csv` (50개 화합물 전체 물성·입체화학·양성자화 플래그 테이블)

---

### 1. 데이터 무결성 및 핵심 통계

| 항목 | 결과 | 비고 |
| --- | --- | --- |
| CSV 행 수 | **50개** | 공식 웹 문서 표기(54개) 대비 **4개 적음** |
| 누락 ID (`A_001`~`A_054`) | **`A_003`, `A_011`, `A_013`, `A_024`** (4개) | 중복 ID 및 결측치 없음 |
| 컬럼 구성 | `Molecule_Name`, `CXSMILES (CDD Compatible)` | 결측치 0건 |
| 공통 핵심 모티프 | 2-aminobenzimidazole-5-carboxamide (50/50) | `A_005`만 벤즈이미다졸 할로겐 치환기 없음 (나머지 49개는 Cl 또는 F) |
| Bemis-Murcko 스캐폴드 | **13개** (Generic ring framework 12개) | 상위 3개 스캐폴드가 전체의 76% (38/50) 차지 |
| 원문 Formal Charge | 전부 `0` (중성 입력) | pH 7.4 양성자화 상태 반드시 별도 할당 필요 |

#### 물성 분포 (50개 화합물)
- **MW**: 341.80 ~ 478.91 Da (중앙값 414.89, 평균 414.21)
- **cLogP**: 2.10 ~ 5.02 (중앙값 3.72, 평균 3.68)
- **TPSA**: 73.05 ~ 119.22 Å² (중앙값 82.06)
- **HBD / HBA**: 3~5 / 4~6
- **Rotatable Bonds**: 4~8 (중앙값 5)

#### Bemis-Murcko 스캐폴드 상위 분포
1. `SCAF_01` (**23개**): 아제티딘-2-아미노벤즈이미다졸 + 페닐 아미드 (`A_002, A_006, A_007, A_009, A_014, A_015, A_019, A_020, A_021, A_023, A_025, A_031, A_032, A_036, A_037, A_039, A_042, A_043, A_044, A_046, A_047, A_050, A_054`)
2. `SCAF_02` (**9개**): 아제티딘-2-아미노벤즈이미다졸 + **아이소인돌린** 아미드 (`A_005, A_018, A_027, A_029, A_033, A_034, A_035, A_048, A_052`)
3. `SCAF_03` (**6개**): **피롤리딘**-2-아미노벤즈이미다졸 + 페닐 아미드 (`A_001, A_010, A_017, A_022, A_038, A_041`)
4. 기타 소수 스캐폴드 (**10개 스캐폴드, 총 12개 화합물**):
   - 에틸렌디아민 비고리형 (`SCAF_04`, n=2): `A_004`, `A_040`
   - 피롤리디노-아닐린 (`SCAF_05` n=2: `A_008, A_051`; `SCAF_11` n=1: `A_045`)
   - 아제티딘메틸 (`SCAF_06`, n=1: `A_012`), 퀴놀린 (`SCAF_07`, n=1: `A_016`), 아이소퀴놀린 (`SCAF_08`, n=1: `A_026`), 사이클로프로필페닐 (`SCAF_09`, n=1: `A_028`), 1-아미노사이클로프로필메틸 (`SCAF_10`, n=1: `A_030`), 피페리딘 (`SCAF_12`, n=1: `A_049`), 피롤리딘+아이소인돌린 (`SCAF_13`, n=1: `A_053`)

---

### 2. 특이 및 주의 화합물

#### (1) CXSMILES 확장 입체화학 / 라세미체 (3개)
원문 `|` 뒤의 확장 태그(`cxsmiles_ext_tag`)를 별도 보존했으며, 모두 RDKit `STEREO_AND` 라세미체입니다 (미지정 카이랄 중심은 0개).
- **`A_022`**: `|&1:16|` (3-아미노피롤리딘 라세미체)
- **`A_041`**: `|&1:17|` (3-아미노피롤리딘 라세미체)
- **`A_053`**: `|&1:20|` (3-아미노피롤리딘 + 아이소인돌린 라세미체 — **라세미체 + 다중 염기성 아민 동시 해당**)

> **RBFE 처리 주의**: 라세미체는 `(R)`과 `(S)` 거울상 이성질체를 각각 계산한 뒤, 동일한 농도(1:1) 가정 하에 겉보기 결합 자유에너지를 Boltzmann 합성(`ΔG_rac = -RT ln(0.5 * (exp(-ΔG_R/RT) + exp(-ΔG_S/RT)))`)하거나 우세 이성질체 보정을 적용해야 합니다.

#### (2) 거울상 이성질체 쌍 (2쌍, 4개 화합물)
연결 구조(`canonical_flat_smiles` / `InChIKey` 앞 14자리)가 완전히 같고 피롤리딘 C3 입체화학만 반대인 쌍:
- **`STEREO_GRP_01`**: `A_001` (`R`) ↔ `A_010` (`S`)
- **`STEREO_GRP_02`**: `A_017` (`R`) ↔ `A_038` (`S`)

> **팁**: 3-아미노피롤리딘 거울상 이성질체 직접 변환은 링 플립/입체반전으로 위상 오차가 생기기 쉬우므로, 아키랄인 3-아미노아제티딘 대응체(`A_014` ↔ `A_001`/`A_010`, `A_019` ↔ `A_017`/`A_038`)를 허브로 연결하는 엣지 구성이 수렴에 훨씬 유리합니다.

#### (3) 양성자화(pKa) 집중 검토 후보 (총 10개)
전체 50개 중 **40개는 지방족 염기성 아민 1개**(`+1` 예상), **10개는 지방족 염기성 아민 2개**를 가집니다.

- **[Group A] 비감쇄 염기성 지방족 아민 2개 (`+2` 매우 유력 — pH 7.5 확정 기준, 4개)**:
  - **`A_027`** (PDB 레퍼런스 리간드!), **`A_035`**, **`A_048`**, **`A_053`** (라세미체)
  - 모두 좌측 아제티딘/피롤리딘 + 우측 비치환 또는 N-Me 아이소인돌린(벤질릭 아민, 용액 pKa ~8.5–9.3) 보유 → **HEPES pH 7.5**에서는 양쪽 아민 모두 강하게 양성자화되어 **순전하 `+2`가 우세(>90%)**합니다.
- **[Group B] 전자 끌기 기(플루오로에틸) 인접 아민 (`0` vs `+1` 검토 → 순전하 `+1` vs `+2`, 6개)**:
  - **`A_052`** (`-CH2CH2F`, monofluoroethyl): pKa ~6.8–7.5로 **pH 7.5에서 가장 민감한 `0` vs `+1` (순전하 `+1` vs `+2`) 최우선 경계 후보**.
  - **`A_005`**, **`A_029`**, **`A_033`** (`-CH2CHF2`, difluoroethyl): pKa ~5.0–5.5로 아이소인돌린 N은 중성(순전하 `+1`) 유력 (`A_005`는 벤즈이미다졸 6-Cl이 없어 코어 염기성도 함께 확인 권장).
  - **`A_018`**, **`A_034`** (`-CH2CF3`, trifluoroethyl): pKa ~3.5–4.0으로 아이소인돌린 N 중성(순전하 `+1`) 매우 유력.
- **[Group C] 참고용 약염기성 질소 (5개)**:
  - 아닐린형 피롤리딘 (`A_008`, `A_045`, `A_051`), 퀴놀린/아이소퀴놀린 (`A_016`, `A_026`): 일반 pH에서 비양성자화(0) 예상.

---

### 3. `reference_complex.pdb` 구조 점검 요약

#### 체인 및 결손(Gap) 현황
- **결정 격자**: `CRYST1 93.317 93.317 61.281 90.00 90.00 120.00 P 63`
- **수소 원자**: 없음 (중원자만 포함) / **`ANISOU` 레코드**: 1,462줄 포함
- **AltLoc**: **`B:VAL57`** 1개 잔기에 `A`(occ=0.50), `B`(occ=0.50) 존재 → 전처리 시 단일 conformer 선택 필수
- **누락 측쇄 / 백본 원자**: 해소된 189개 잔기 중 **없음 (완전)**
- **Histidine 잔기 (3개)**: `B:HIS47`, **`B:HIS51`** (촉매 3잔기, `LIG`와 3.38 Å), **`B:HIS60`** (`ZN` 배위)

| 체인 | 추정 도메인 | 잔기 수 | 잔기 범위 | 결손 구간 (Gap) | 비고 |
| --- | --- | ---: | --- | --- | --- |
| **Chain A** | NS2B cofactor | 38 | `ASP 50` – `LYS 87` | **없음** | `A:ASP81`–`SER83`이 리간드 포켓 형성 |
| **Chain B** | NS3 protease | 151 | `MET 17` – `ILE 172` | **`28–32` (5잔기 누락, `GLN27`–`TYR33`)** | 결손 양단과 `LIG` 거리: 13.74 Å (`GLN27`), 18.02 Å (`TYR33`) |

#### `HETATM` 구성 및 리간드 일치 여부
- **결정수 (`HOH`)**: **0개** (이미 제거된 상태)
- **이온 (`ZN C 101`)**: **1개** (`Zn2+`, mean B=98.23)
  - 배위 원자: `B:MET17.N` (2.18 Å, N-말단), `B:HIS60.NE2` (2.27 Å)
  - `LIG`까지의 최소 거리: **26.26 Å** (활성 부위와 멀리 떨어진 결정 표면/N-말단 배위 이온)
- **리간드 (`LIG B 201`)**: 27개 중원자 (`C19 Cl N6 O`, mean B=85.43)
  - **CSV 일치 결과**: RDKit 연결성 그래프 동형 및 `AssignBondOrdersFromTemplate` 검증 결과 **`A_027`과 100% 일치**!

#### 결정구조(`A_027`)에서 얻은 결합 모드 & 토토머 핵심 단서
- **S1 포켓 염다리**: 아제티딘 `N4` ↔ `B:ASP129.OD2` (3.11 Å) 및 `B:GLY159.O` (2.83 Å) → 좌측 아민 **양성자화(`+1`) 강력 지지**.
- **2-아미노벤즈이미다졸 토토머 확정**:
  - Cl 인접 고리 질소 `N2` ↔ `B:PHE130.O` (**2.41 Å**, 강한 수소결합) + 2-NH 링커 `N3` ↔ `B:ASP129.OD1` (**2.83 Å**), 반면 반대편 고리 질소 `N5`는 4.0 Å 내 수용체 없음.
  - 따라서 **6-Cl 쪽 `N2`가 `-NH-`, 반대편 `N5`가 `=N-`인 토토머**로 50개 리간드 전체의 벤즈이미다졸 토토머를 통일하는 것이 구조적으로 타당합니다.
- **아이소인돌린 방향**: 아이소인돌린 `N1` ↔ `A:ASP81.O` (3.19 Å), `A:GLY82.O` (3.69 Å) (NS2B 루프 백본 카보닐과 수소결합).
- **촉매 3잔기 인접**: 아미드 `N` ↔ `B:GLY151.O` (3.13 Å), `B:HIS51` (3.38 Å), `B:SER135` (3.42 Å), `B:ASP75` (3.63 Å).

---

### 4. RTX 4090 데스크톱 `GROMACS + pmx` 전처리 체크리스트

#### Step 1. 단백질(`reference_complex.pdb`) 정제 및 토폴로지 준비
- [ ] `ANISOU` 레코드 제거 및 `B:VAL57` AltLoc 정리 (`A` conformer만 유지, occupancy 1.00 정규화).
- [ ] `LIG B 201` 분리 저장 (`ref_lig_A027.pdb`) 및 `ZN C 101` 처리 방침 확정 (활성 부위에서 26.26 Å 이격된 N-말단/표면 Zn이므로 제거 후 `B:HIS60` 중성화 권장; 유지 시 비결합/거리 구속 검증 필요).
- [ ] **Chain B 결손 루프(`28–32`, `GLN27`–`TYR33`) 처리**:
  - 옵션 1(권장): `PDBFixer` 또는 `MODELLER`로 DENV-2 NS3 서열 기준 5잔기 루프 모델링 후 짧은 완화 수행.
  - 옵션 2(차선): `ACE`/`NME` 중성 캡핑으로 chain break 처리(미캡핑 상태로 `pdb2gmx` 통과시켜 비정상 장거리 펩타이드 결합이 생기지 않도록 주의).
- [ ] 양 체인 말단 캡핑 여부 결정 (`Chain A: ASP50–LYS87`, `Chain B: MET17–ILE172` 모두 절단된 도메인이므로 `ACE`/`NME` 캡핑 권장).
- [ ] **Histidine 및 포켓 잔기 양성자화 (`PROPKA` / `PDB2PQR` + 수동 수소결합 검증)**:
  - 특히 촉매 `B:HIS51` (`HID` 기본, pH 7.5 기준 `PROPKA`로 `HID` vs `HIP` 교차 확인), `B:ASP75`, `B:ASP129`, `A:ASP81` 상태 확인.
  - 어세이 조건 **HEPES pH 7.5** 확정 반영 완료.
- [ ] `gmx pdb2gmx` (Amber ff14SB 또는 ff99SB-ILDN + TIP3P 권장, `pmx` 호환 확인) 실행 후 수소 추가 및 에너지 최소화(EM) 검증.

#### Step 2. 리간드 pKa, 토토머, 입체화학 및 3D Conformer 준비
- [ ] 어세이 pH 기준으로 **10개 pKa 플래그 화합물**(`A_027, A_035, A_048, A_053` 및 `A_052, A_005, A_029, A_033, A_018, A_034`)의 지배적 마이크로종 확정 (예: Epik/Dimorphite-DL/Uni-pKa/QM-pKa 검토).
- [ ] 50개 리간드 전체에서 **2-아미노벤즈이미다졸 토토머를 결정구조 기준(`N2-H`, Cl 인접 `-NH-`)으로 통일**.
- [ ] 라세미체 3종(`A_022`, `A_041`, `A_053`)을 `(R)`/`(S)` 6개 단일 이성질체로 전개하여 총 **53개 입체이성질체** 입력 생성 (`cxsmiles_ext_tag` 기반 추적 유지).
- [ ] **`A_027` (`LIG B 201`) 결정 포즈를 템플릿으로 MCS 기반 구속 정렬(constrained embedding / docking)** 수행하여 53개 리간드의 일관된 초기 3D 바인딩 포즈 확보 (특히 아미드 평면, 벤즈이미다졸 코어, S1 아제티딘/피롤리딘 위치 고정).
- [ ] 초기 포즈의 단백질 충돌(clash) 및 핵심 H-bond(`ASP129`, `PHE130`, `GLY151`) 육안/스크립트 점검.

#### Step 3. 리간드 파라미터화 및 `pmx` Perturbation Network 설계
- [ ] 각 리간드(정확한 순전하 `+1` 또는 `+2` 반영)에 대해 **AM1-BCC (`antechamber` / `openff-toolkit` + `acpype`) + GAFF2 또는 OpenFF 2.x** 토폴로지 생성 및 전하 합 검증.
- [ ] **순전하별 네트워크 분리 또는 전하 보정 전략 수립**:
  - `+1` 그룹(최소 40개 + 플루오로에틸 중성화 후보)과 `+2` 그룹(`A_027, A_035, A_048, A_053` 등)이 공존할 경우, **전하 보존 엣지(`+1↔+1`, `+2↔+2`)를 기본 백본**으로 구축.
  - `+1↔+2` 연결이 필요하면 `pmx` co-alchemical ion(동시 이온 변환) 또는 Rocklin/Chen 해석적 보정 적용 및 최소 연결 엣지 검증.
- [ ] **거울상 이성질체 쌍(`A_001/A_010`, `A_017/A_038`) 및 라세미체(`A_022`, `A_041`, `A_053`)**은 아제티딘 허브(`A_014`, `A_019`, `A_031`, `A_054`, `A_027`)를 통해 연결하고, 사이클 폐합(cycle closure) 검증용 중복 엣지 포함.
- [ ] `pmx atomMapping` + `pmx ligandHybrid` 실행 후 매핑 누락/링 개폐 오류(`SCAF_04` 에틸렌디아민 ↔ 고리형 아제티딘 등) 사전 점검.

#### Step 4. 시뮬레이션 검증 (Production 전 파일럿)
- [ ] 레퍼런스 리간드 `A_027` 복합체 단독 **10–20 ns 일반 MD**를 먼저 돌려 포켓 안정성, Chain B `28–32` 루프 거동, `ASP129`/`PHE130`/`ASP81` H-bond 유지 여부 및 리간드 RMSD (< 2.0 Å) 확인.
- [ ] `A_027` ↔ 유사체(예: `A_035` 또는 `A_054`) 1~2개 파일럿 엣지로 `pmx` non-equilibrium switching(또는 equilibrium FEP) 파이프라인 및 수렴성(forward/reverse work overlap) 검증 후 전체 맵 확장.

---

## Alchemistry 2027 — 어세이 pH 확인, 수용체 PDB 정제 및 GROMACS EM 드라이런 기록

### 1. 공식 문서 및 어세이 pH 확인 결과

1. **공식 Hugging Face `README.md` (`data/raw/README.md`) 확인**
   - 최종 블라인드 테스트셋 개수는 **50개**로 확정 (`A_003, A_011, A_013, A_024` 제외).
   - `alchemistry-2027-challenge_reference_complex.pdb`의 `LIG`가 50개 중 하나(`A_027`)임이 공식 명시됨.
   - 제출 단위: 화합물당 결합 자유에너지($\Delta G$) 및 불확실도(**kcal/mol**), 상대 자유에너지(RBFE) 방식은 perturbation network 동시 제출.

2. **어세이 조건: HEPES pH 7.5 확정** (사용자 확인 반영)
   - **pH 7.5 기준 단백질·리간드 양성자화 재평가**:
     - **단백질 히스티딘**: `B:HIS47`, `B:HIS60`은 `HID` 유지. 촉매 3잔기 `B:HIS51`도 `HID`가 기본 상태이나 pH 7.5는 pH 8.5보다 `His51` $\text{p}K_a$(~6.5–7.2)에 가까우므로 내일 4090에서 `PROPKA`/포켓 정전기 교차 확인 권장. (수용체 EM 드라이런 결과는 그대로 유효.)
     - **비치환/N-Me 아이소인돌린 4종 (`A_027`, `A_035`, `A_048`, `A_053`)**: 벤질릭 2°/3° 아민($\text{p}K_a \approx 8.5\text{--}9.3$)이 **pH 7.5에서 강하게 양성자화(>90%)** → 레퍼런스 리간드 **`A_027`을 포함한 4종 모두 순전하 `+2`가 매우 유력**! (포켓 내 `A:ASP81.O` 3.19 Å / `OD2` 5.16 Å 음전하 환경도 `+2`를 지지.)
     - **모노플루오로에틸 아이소인돌린 1종 (`A_052`, `-CH2CH2F`)**: 예상 $\text{p}K_a \approx 6.8\text{--}7.5$로 **pH 7.5에서 가장 민감한 `0` vs `+1` (순전하 `+1` vs `+2`) 최우선 경계 후보**.
     - **디/트리플루오로에틸 아이소인돌린 5종 (`A_005`, `A_029`, `A_033`, `A_018`, `A_034`)**: `-CH2CHF2`($\text{p}K_a \approx 5.0\text{--}5.5$), `-CH2CF3`($\text{p}K_a \approx 3.5\text{--}4.0$) → pH 7.5에서 아이소인돌린 N은 중성(순전하 **`+1`**) 유력 (단, `A_005`는 벤즈이미다졸 6-Cl이 없어 코어 $\text{p}K_a$만 한 번 더 점검).
     - **나머지 40개 화합물**: 좌측 지방족 아민 1개만 양성자화 → 순전하 **`+1`**.
   - **RBFE(`pmx`) 네트워크 핵심 시사점**: 기준 결정 리간드 `A_027`이 `+2`인 반면 주력 시리즈(~45개)는 `+1`이므로, **`+1` 클러스터와 `+2` 클러스터를 분리 설계한 뒤 co-alchemical ion / 전하 보정 엣지로 연결**하는 전략이 필수입니다.

---

### 2. 수용체 PDB 정제 (`scripts/02_prep_receptor_pdb.py`)

입력: `data/raw/alchemistry-2027-challenge_reference_complex.pdb`
산출물:
- `data/prepared/receptor_clean_capped.pdb` (1,446 heavy atoms, 3개 체인, 195잔기)
- `data/prepared/ref_lig_A027.pdb` (27 heavy atoms + `CONECT`)
- `data/prepared/ref_zn_removed.pdb` (1 atom, 표면 결정 Zn 백업)

#### 적용한 구조 결정 근거
- **`ANISOU` 제거** 및 **`B:VAL57` AltLoc 정리**: conformer `A`만 유지 (`occ=1.00`, `B` 4개 원자 제거).
- **`ZN C 101` 제거**: 활성 부위 리간드(`LIG`)에서 **26.26 Å** 떨어진 표면 N-말단(`B:MET17.N` 2.18 Å, `B:HIS60.NE2` 2.27 Å) 배위 이온.
- **이황화 결합 없음**: 전체 시스테인 `B:CYS143` 단일 잔기.
- **히스티딘 3개 전원 `HID` 지정** (수소결합 기하 구조 + pH 7.5 기준):
  - `B:HIS47` → `HID` (`ND1···B:VAL40.O` 3.21 Å 수용체 / `NE2···B:LYS84.N` 2.96 Å 공여체)
  - `B:HIS51` (촉매 3잔기) → `HID` (`ND1···B:ASP75.OD2` 2.48 Å / `NE2···B:SER135.OG` 2.97 Å)
  - `B:HIS60` → `HID` (`ND1···A:LEU53.O` 3.20 Å, `A:GLU52.OE2` 3.61 Å)
- **Chain B 결손부(`28–32`, `GLN27.C–TYR33.N` 4.43 Å) 및 절단 말단 중성 캡핑**:
  - 단일 체인으로 두면 4.43 Å 비정상 펩타이드 결합이 생기므로 `Chain B`(`17–27`)와 `Chain C`(`33–172`)로 분리하고, 3개 세그먼트 양 끝에 `ACE`/`NME` 중성 캡을 충돌 없이 배치(최소 비결합 거리 2.17–3.48 Å).

---

### 3. GROMACS CPU 전처리 및 EM 드라이런 결과 (`scripts/03_gmx_em_dryrun.sh`)

- **실행 환경**: `/usr/bin/gmx` (`GROMACS 2021.4-Ubuntu-2021.4-2`), 8 OpenMP threads (총 소요 시간 **28초**)
- **역장 / 물 모델**: `amber99sb-ildn` + `TIP3P`
- **설정 파일**: `configs/ions.mdp`, `configs/em.mdp`
- **작업 디렉토리**: `outputs/gmx_em_dryrun/`

| 항목 | 결과 |
| --- | --- |
| `Protein_chain_A` (NS2B `ACE49–NME88`) | 40잔기, 578 atoms, 전하 `-6 e` |
| `Protein_chain_B` (NS3 `ACE16–NME28`) | 13잔기, 195 atoms, 전하 `0 e` |
| `Protein_chain_C` (NS3 `ACE32–NME173`) | 142잔기, 2,123 atoms, 전하 `+4 e` |
| **단백질 합계** | **195잔기, 2,896 atoms, 순전하 `-2 e`** |
| 시뮬레이션 박스 | Dodecahedron (`-d 1.0 nm`), 부피 **282.70 nm³** |
| 용매 / 이온 | `SOL` 8,230 (`TIP3P`), `NA` 28, `CL` 26 (중화 + 0.15 M NaCl) |
| **전체 시스템 원자 수** | **27,640 atoms** |
| **EM 수렴 결과 (`steep`, `emtol=500`)** | **2,085 steps 수렴 완료** |
| 최종 `Potential Energy` | **`-4.4372e+05 kJ/mol`** |
| 최종 `Maximum force (Fmax)` | **`450.24 kJ/mol/nm`** (atom 1320) |
| 최종 `Norm of force` | `11.60 kJ/mol/nm` |

---

### 4. Chain B 결손 루프 (`28–32`, `KGILG`) 복원 및 EM 재검증 (`scripts/02b_graft_loop_4m9k.py`)

- **템플릿 탐색 (`pdb-database` 스킬, RCSB PDB)**:
  - DENV-2 NS3 서열 유사도 검색(≥95% identity) 결과 동일 서열의 고해상도 결정구조 **`4M9K` (1.46 Å)** 및 `9T4P` (1.95 Å) 확보.
  - `4M9K` Chain A `1024–1036` (`RIKQ`**`KGILG`**`YSQI`)이 결손 5잔기(`LYS28-GLY29-ILE30-LEU31-GLY32`) 포함 중원자 100% 완전 해석 상태.
- **루프 이식 결과 (`data/prepared/receptor_loop_fixed_capped.pdb`)**:
  - 양측 앵커(`24–27`, `33–36`) Kabsch 중첩 백본 RMSD: **`0.342 Å`** (`9T4P`도 `0.390 Å`로 동일 배향).
  - 이식 직후 최소 비결합 거리 `2.97 Å` (충돌 없음), 결손 없는 **2체인 수용체**(`Chain A: ACE49–NME88`, `Chain B: ACE16–NME173`, 198잔기, 1,474 heavy atoms).
- **GROMACS EM 검증 (`outputs/gmx_em_loop_fixed/`)**:
  - 시스템 구성: **27,620 atoms** (`Protein_chain_A` `-6 e`, `Protein_chain_B` `+5 e` [`LYS28` 복원 반영], 순전하 `-1 e`, `SOL` 8,203, `NA` 27, `CL` 26).
  - **수렴**: `1,571 steps` (41초) 만에 `Fmax < 500` 수렴 (`Potential Energy = -4.3931e+05 kJ/mol`, `Fmax = 495.14 kJ/mol/nm`).
  - **EM 후 접합부 펩타이드 결합 길이**: `GLN27.C–LYS28.N = 1.338 Å`, `GLY32.C–TYR33.N = 1.322 Å` (이상치 1.33 Å와 완벽 일치).

---

### 5. 내일 RTX 4090 데스크톱 인계 포인트

1. **시스템 크기 이점**: 전체 약 **27.6k atoms**로 매우 컴팩트하여 RTX 4090에서 빠른 샘플링이 가능합니다.
2. **이온 강도 옵션**: 드라이런은 표준 `0.15 M NaCl`로 검증했으며, 실제 어세이 버퍼(`~50 mM NaCl`)에 맞추고 싶으면 `genion -conc 0.05`로만 조정하면 됩니다.
3. **결손 루프(`28–32`) 선택지**: `LIG`에서 13.7–18.0 Å 떨어져 있으므로 검증된 `ACE`/`NME` 캡핑 구조를 그대로 쓰거나(필요 시 `GLN27`/`TYR33` Cα 약한 거리/위치 구속), 원하면 4090 환경에서 `PDBFixer`/`MODELLER`로 5잔기 루프를 채워 넣을 수 있습니다.
4. **리간드 연결 순서**:
   - `data/prepared/ref_lig_A027.pdb`를 3D 템플릿으로 53개 입체이성질체(50개 중 라세미체 3종 전개) MCS 정렬 + `N2-H` 토토머 통일.
   - `AmberTools`/`acpype`(GAFF2 + AM1-BCC) 또는 `OpenFF` 파라미터화 후, `data/prepared/receptor_clean_capped.pdb` 기반 복합체 `topol.top`에 결합.
   - `A_027, A_035, A_048, A_053` (`+2` 유력) 및 **`A_052` (pH 7.5 경계선, `+1` vs `+2`)**의 정확한 $\text{p}K_a$/마이크로종 확정 후, `+1` 그룹과 `+2` 그룹을 전하 보존 백본 + co-alchemical ion/전하 보정 엣지로 연결한 `pmx` 네트워크 구축 → 파일럿 10–20 ns MD 후 본 FEP 실행.

---

## Alchemistry 2027 — GROMACS 2025.6 Build, Dual-FF (`OpenFF 2.3.0` + `GAFF2`) Parameterization & 10 ns Pilot MD

### 1. Engine & Environment Setup (Ryzen 9 9950X + RTX 4090)

- **GROMACS 2025.6** (`scripts/00b_build_gmx_2025_6.sh` → `.local/gromacs-2025.6/bin/gmx`):
  - Compiled from source with **CUDA 12.9 (`sm_89` Ada Lovelace)** + **Zen 5 `AVX_512`** + `fftw-3.3.10-avx512` + `OpenMP`.
  - Installed `pmx` `amber14sbmut.ff` and `amber99sb-star-ildn-mut.ff` directly into `.local/gromacs-2025.6/share/gromacs/top/`.
  - Achieved **1,445–1,469 ns/day** (~10 min per 10 ns) on the 27,620-atom solvated DENV-2 NS2B-NS3 complex (`-nb gpu -pme gpu -bonded gpu -update gpu`).
- **Self-Contained Dual-FF Environment** (`.local/alchemi_env`):
  - `OpenFF Toolkit 0.18.0` + `OpenFF Interchange 0.5.2` + `openff-forcefields 2026.01.0` (**`OpenFF 2.3.0 "Sage 2.3"` + `AshGC` `openff-gnn-am1bcc-1.0.0.pt` AM1-BCC ELF10 charges**)
  - `AmberTools 26.0` + `acpype 2023.10.27` (**`GAFF2` + `sqm` AM1-BCC charges**)
  - `pmx`, `RDKit 2026.09.3`, `Cinnabar 0.6.1`, `MDTraj 1.11.1`, `OpenMM 8.6.1`.

---

### 2. `PROPKA 3.5.1` pH 7.5 Receptor Audit & `Amber ff14SB` Topology

- **`PROPKA 3.5.1` at pH 7.5** (`outputs/propka/complex_A027_pH7.5.pka`):
  - `B:HIS47`: $\text{p}K_a = 2.98$ → **`HID`** (100% neutral)
  - Catalytic `B:HIS51`: $\text{p}K_a = 4.98$ (coupled `B:ASP75` $\text{p}K_a = 3.20$) → **`HID`** (>99.7% neutral at pH 7.5)
  - `B:HIS60`: $\text{p}K_a = 6.14$ → **`HID`** (~95.8% neutral at pH 7.5)
  - Active-site carboxylates `A:ASP81` ($\text{p}K_a = 1.83$) and `B:ASP129` ($\text{p}K_a = 3.04$) are 100% deprotonated (`-1`).
- **Receptor Topology** (`data/prepared/receptor_ff14sb/`):
  - `Amber ff14SB` (`amber14sbmut.ff`) + `TIP3P`, 198 residues (`Chain A: ACE49–NME88`, `-6 e`; `Chain B: ACE16–NME173` with `4M9K` `28–32 KGILG` loop, `+5 e`), 2,958 protein atoms, net charge `-1.000 e`.

---

### 3. 10 ns NPT Pilot MD Validation: `A_027 (+2)` vs `A_027 (+1)`

Protocol: Steepest-descent EM → 100 ps NVT (`298.15 K`, restrained) → 200 ps NPT (`298.15 K`, `1.0 bar` `C-rescale`, restrained) → **10.0 ns unrestrained NPT MD** (`scripts/05_setup_and_run_pilot_md.py`, `scripts/06_analyze_pilot_md.py` → `outputs/pilot_md/pilot_md_summary.json`).

| Metric (10.0 ns unrestrained NPT, `ff14SB + OpenFF 2.3.0 + TIP3P`) | `A_027 (+2)` (`A_027_q2_openff230`) | `A_027 (+1)` (`A_027_q1_openff230`) | Interpretation |
| --- | :---: | :---: | --- |
| Throughput (`RTX 4090`) | `1,445 ns/day` | `1,469 ns/day` | ~10 min per 10 ns |
| NS3 core backbone RMSD | `1.17 ± 0.13 Å` | `1.02 ± 0.11 Å` | Rigid NS3 $\beta$-barrel |
| NS2B full backbone RMSD | `0.98 ± 0.14 Å` | `0.96 ± 0.14 Å` | Closed cofactor stable in `ff14SB` |
| NS2B active-site hairpin (`A:78–85`) RMSD | **`0.95 ± 0.22 Å`** | **`0.99 ± 0.28 Å`** | No hairpin peeling |
| **Ligand heavy-atom RMSD (all 10 ns)** | **`0.85 ± 0.19 Å`** | `3.62 ± 1.37 Å` | **`+2` locks crystal pose (< 1 Å)** |
| **Ligand heavy-atom RMSD (last 5 ns)** | **`0.84 ± 0.18 Å`** | `4.44 ± 0.23 Å` | `+1` right arm swings out |
| `N4` (azetidine) ↔ `B:ASP129.OD` (`< 3.5 Å` occ.) | `2.84 ± 0.33 Å` (**`96.4%`**) | `3.17 ± 0.85 Å` (`80.8%`) | S1 salt bridge retained |
| `N2-H` (benzimidazole) ↔ `B:PHE130.O` | `2.77 ± 0.10 Å` (**`99.8%`**) | `3.21 ± 0.54 Å` (`69.9%`) | Confirms `N2-H` tautomer |
| `N3` (exocyclic `2-NH`) ↔ `B:ASP129.OD` | `2.89 ± 0.20 Å` (**`97.5%`**) | `2.90 ± 0.37 Å` (`96.1%`) | S1 bidentate H-bond |
| `NH` (carboxamide) ↔ `B:GLY151.O` | `3.05 ± 0.20 Å` (**`96.6%`**) | `5.17 ± 0.65 Å` (`2.1%`) | Lost when isoindoline is neutral |
| **`N1` (isoindoline) ↔ `A:ASP81.O` (NS2B)** | **`2.80 ± 0.12 Å` (`99.8%`)** | `8.84 ± 3.07 Å` (`12.8%`) | **Proves crystal `A_027` is `+2`** |
| Waters within `3.5 Å` of isoindoline `N1` | `1.23 ± 0.55` | `1.11 ± 0.88` | Ordered bridging hydration shell |

**Key Conclusion**: `Amber ff14SB + TIP3P` maintains sub-Ångström receptor & NS2B hairpin stability (`0.95 Å`), and **`A_027 (+2)`** reproduces every crystallographic contact (`0.84 Å` ligand RMSD, 96–100% H-bond occupancy), definitively confirming `+2` for the unattenuated isoindoline sub-series (`A_027, A_035, A_048, A_053`).

---

### 4. All 55 Pocket-Relaxed 3D Poses & 110 Dual-FF Topologies

- **55 Microspecies Prepared** (`scripts/07a_generate_55_poses.py` → `outputs/ligands_55_manifest.csv`, `outputs/ligands_poses/`):
  - **50 compounds → 53 primary stereoisomers** (`A_022_R/S`, `A_041_R/S`, `A_053_R/S`) + **2 charge-bridge / pKa-borderline companions** (`A_027_q1`, `A_052_q2`).
  - Unified **`N2-H` tautomer** across 55/55 species; explicit 0°/180° aryl ring-flip & $N^+$ ammonium invertomer sampling + analytical `MMFF94s + Amber ff14SB` pocket L-BFGS relaxation + congeneric ring-flip consensus.
  - **Quality metrics across all 55 poses**: minimum heavy-atom distance to receptor = **`2.41 Å`** (no steric clashes; crystal `A_027` = `2.41 Å`), `coreRMSD ≤ 0.101 Å`, `E_inter = -46.6 to -74.0 kcal/mol`, 100% `(R)/(S)` stereocenter retention.
- **110 GROMACS / `pmx` Topologies Parameterized** (`scripts/07b_parameterize_all_dual_ff.py` → `outputs/ligands_param/<species_id>/{gaff2,openff230}/`):
  - **`gaff2`**: `GAFF2` + `AmberTools 26 sqm` `AM1-BCC`
  - **`openff230`**: `OpenFF 2.3.0 ("Sage 2.3")` + `AshGC` (`openff-gnn-am1bcc-1.0.0.pt` AM1-BCC ELF10)
  - Exact integer charge sums (`< 1e-7 e`) enforced across all 110 `lig.itp` files.

---

## 09 — Crystallographic waters: what the PDB says, and what our runs do

Written 2026-12-23, to settle rule 0 of `notes/05_decisions_and_automation.md`. The question was whether to
restore crystallographic waters into a reference complex that arrived with every
`HOH` stripped. It turned out to have a sharper answer than expected, and also to
have uncovered a defect in our own runs.

---

### 1. There is no DENV ligand complex to copy waters from

A survey of every DENV NS2B-NS3 protease entry in the PDB (12 protease-domain
entries, found two independent ways — a sequence search at 40% identity within
*Dengue* taxonomy, and a text search for an "NS2B" polymer entity) returns:

- **no non-peptidic small-molecule active-site inhibitor complex, for any
  serotype.** The only active-site ligand complexes are `3U1J` (aprotinin, a
  protein inhibitor, 1.80 Å) and `3U1I` (covalent peptide aldehyde
  Bz-Nle-Lys-Arg-Arg-al, 2.30 Å). The three allosteric-inhibitor entries
  `6MO0`/`6MO1`/`6MO2` have **zero waters modelled**.
- **no benzimidazole or aminobenzimidazole** anywhere in a DENV protease entry.
  A substructure search for the core within *Dengue* returns only NS5 RdRp
  fragment entries.

So "restore the waters from the ligand complex" was never an option: the entry
does not exist.

**What does exist, and is better.** The same chemotype — 2-aminobenzimidazole
with an amide linker and a basic saturated-amine substituent — has
high-resolution structures on the **ZIKV ortholog**, from the ASAP Discovery /
XChem campaign: `7H2I` (1.32 Å), `7H1I` (1.41 Å), `7HPD` (1.63 Å), `7I9O`
(1.96 Å), `7IA4`/`7IAC` (2.1 Å), with waters modelled, at resolutions no DENV
ligand complex reaches. Differences to keep in mind: DENV-2 has **Phe130** where
ZIKV has Tyr130 (the backbone carbonyl acceptor is conserved, the hydroxyl is
not) and **Pro132** where ZIKV has Ala132.

Sources: Ni et al., *Nat Commun* 16:8930 (2025), doi:10.1038/s41467-025-63602-z;
Kenton et al., *bioRxiv* 2025, doi:10.1101/2025.06.19.660642; Noble, Seh, Chao,
Shi, *J Virol* 86:438 (2012), doi:10.1128/JVI.06225-11; Yildiz et al., *ACS Chem
Biol* 8:2744 (2013), doi:10.1021/cb400612h.

### 2. Four recurrent sites; only one is buried

Across 13 superposed protein copies, 182 waters fall within 4.2 Å of the
S1/S2/catalytic residue set, clustering into 85 sites of which 44 recur in two
or more independent entries. Four matter:

| site | held by | SASA (open / closed frame) | fate under a substrate-like ligand |
|---|---|---|---|
| **C1** | Ser163 OG, Leu149 O, Ala164 O, Asn152 N, Gly151 N | **0% / 0%** | none — it is ~7 Å *below* the S1 floor, nearest ligand atom 6.3–7.7 Å |
| **C12** | Asp75 OD1, Val72 O, NS2B Asp81 O | 34% / 20% | **bridges** ligand → protein |
| **C8** | Tyr150 OH, Phe130 O | 13% / 20% | displaced by the P1 group (1.6 Å from the P1 Arg in `3U1I`) |
| **C4** | His51 NE2, Ser135 OG, Pro132 O | 22% / 30% | displaced — it is the nucleophilic/deacylating water |

C1 recurs in 8 DENV entries across 3 serotypes **and** in every ZIKV complex
checked, with B-factors well below the mean water B of its structure. It is an
interior water of the fold, not a pocket water.

C12 is the one with a ligand-mediating role, and it is reproduced in three
independent systems: `3U1I` (P2 Arg → water → NS2B Asp81 O 3.08, Val72 O 2.77,
Asp75 OD1 3.42), and ZIKV `7IA4`/`7IAC`, where the **isoindoline NH** contacts
the protein through a water at the same position (ligand N 3.06–3.08 → water →
Val72 O 2.69/2.75, Asp75 OD1 2.84/2.76). The published narratives for that
series do not mention the water; it is in the coordinates, not the text.

### 3. Our reference complex is in the CLOSED conformation

This matters, because in an open DENV-2 frame the NS2B partner of C12 is not
present at all and the whole S2/S3 question is moot. Measured in
`data/raw/alchemistry-2027-challenge_reference_complex.pdb`:

| structure | NS2B modelled | min NS2B → ligand | contacts < 4.5 Å |
|---|---|---|---|
| `3U1I` (DENV-3, closed) | 40–100 | 3.23 Å | Asp75, **Asp81, Gly82**, His51, Thr83 |
| **ours** | 50–87 | **3.19 Å** | **Asp81, Gly82, Ser83** |
| `7H2I` (ZIKV fragment) | 50–88 | 3.50 Å | Met51 only |
| `2FOM`, `9XVJ` (DENV-2) | 43–96 | no ligand | — |

Our ligand touches the same NS2B residues as the closed DENV-3 complex, at the
same distance. **A caution against the metric we tried first:** the minimum
NS2B → Ser135 OG distance does *not* separate open from closed — `3U1I` gives
10.96 Å, the ZIKV complexes 10.83–10.96 Å, ours 11.11 Å, against 12.3–12.5 Å
for the open apo entries. NS2B wraps S2/S3, not the catalytic serine, so a
threshold on that distance is meaningless. The ligand-contact test is the one
that discriminates.

Residue identities at every named site were checked in our own topology and all
twelve match (Leu149, Tyr150, Gly151, Asn152, Ser163, Ala164, Val72, Asp75,
NS2B Asp81, NS2B Ser83, Phe130, Asp129), and our ligand's contacts reproduce the
ZIKV binding mode: Asp129 OD1 2.83, Phe130 O 2.41, Gly151 O 3.07, Asn152 OD1
3.32, Tyr161 OH 3.57 Å.

---

### 4. MEASURED DEFECT: the buried site is filled in one end state and not the other

`scripts/09s_conserved_waters.py` looks for each site in our own equilibrated
structures. Over 12 complex frames (6 edges, both force fields):

| site | occupied | reading |
|---|---|---|
| **C1** | **5/12** | the rest are 5.9–6.7 Å away, i.e. nothing there |
| **C12** | 11/12 (0.92–1.73 Å) | bulk solvent reaches it, as its 20–34% exposure predicts |
| **C8** | 0/12 | displaced by the ligand — exactly as the crystal survey predicts |
| **C4** | borderline, 1.54–2.86 Å | a water is near but not at the centre; not over-read |

**C1 is occupied in one end state and empty in the other in 3 of 6 edges**
(`A_002__A_020:openff230:r1`, `A_002__A_050:gaff2:r1`,
`A_018__A_035:gaff2:r1`). Both end states are grompp'd from the **same**
`em.gro`, so the initial water placement is identical: this is a difference the
alchemical change did not ask for.

**It is not a snapshot artefact.** For the two edges whose complex trajectories
survive, the whole 6 ns was read, 151 and 101 frames:

| run | leg | frames occupied | distinct waters | first entry |
|---|---|---|---|---|
| `A_018__A_035:gaff2:r1` | eq0 (state A) | **120/151 (79%)** | 1 | frame 5 |
| `A_018__A_035:gaff2:r1` | eq1 (state B) | **0/151 (0%)** | — | never |
| `A_002__A_050:openff230:r1` | eq0 | 0/101 | — | never |
| `A_002__A_050:openff230:r1` | eq1 | 1/101 | 1 | frame 74, gone by 75 |

So in `A_018__A_035` a **single** water enters at 0.2 ns and stays for the rest
of state A's equilibration, and in state B's equilibration nothing ever comes
within 5.2 Å. Entry is rare — one lasting event in four trajectories — and once
in, the water does not leave. That is what a 0 Å² site looks like under plain
MD: `gmx solvate` and a rare early entry decide the occupancy, and nothing
afterwards corrects it.

**What this does and does not explain.** It does *not* explain the A_050
complex-reverse drift: `A_020__A_050` has the worst drift of any edge (4.16σ)
with C1 occupied in **both** end states, while `A_018__A_035`, which has the
clean 0.22σ drift, is the edge with the starkest C1 split. Tempting to connect;
the data says no.

**Two errors made getting here, recorded so they are not repeated.** The first
check ignored the periodic box and reported `A_018__A_035`'s site partners
20 Å apart, making an occupied site look empty — the minimum-image convention is
not optional when the site is defined by atoms from two chains. The second
counted a site at 1.73 Å against the same site at 1.22 Å as a presence/absence
difference between end states, which turned one real finding into three; the
script now requires one side to be beyond 3.0 Å before it calls a split.

---

### 5. Where this leaves rule 0 of `notes/05_decisions_and_automation.md`

The draft was "do not restore them, and say so". That is still right for the
pocket, and now for a measured reason rather than an argued one: C8 and C4 are
displaced by the ligand, C12 is filled by bulk solvent in 11 of 12 frames, and
`09r` finds no persistent enclosed void anywhere within 6 Å of the ligand.

But **C1 is outside that radius** — `09r` could not have seen it, and did not —
and it is not being handled. Three options, none of them yet taken:

1. **Place it explicitly** in every leg before solvation, from the superposed
   crystal position, and let it equilibrate. It is equidistant from every
   ligand in a congeneric series, so it should largely cancel in ΔΔG; the point
   is to make it cancel *reliably* rather than appear in half the end states.
2. **Leave it, and check** whether ΔΔG moves. Cheap to test on one edge both
   ways, and the only option that produces a number.
3. **Leave it, and say nothing** — which is the current state and the only
   clearly wrong one, because the occupancy is already inconsistent *within*
   single edges.

Option 1 is a change to `09a` of the same kind as `--minimise-end-states`:
structural, affects every edge, and makes a run incomparable with the 12 already
finished. It should be measured the same way before it is adopted, and that is
the user's call.

C12 is worth a second thought even though it is being filled: if the azetidine
and pyrrolidine substituents differ in how far they reach toward the
Asp75/NS2B-Asp81 cluster, some ligands in the series will contact it directly
and others through this water. That is a displacement/retention switch *within*
a congeneric series, which is the case RBFE handles worst. Nothing measured yet
says it is happening here; it is a place to look.

---

### 6. What the literature says, and the one paper that is our exact stack

Verification marks: **[FT]** = full text read here; **[2°]** = number quoted in a
full text but attributed to a paper we could not open; **[⚠]** = unverified.

#### The default is "retain" — stated as a checklist item with no criterion

Hahn et al. 2022, the protein-ligand benchmark best-practices paper co-authored
by Gapsys, Tresadern, Schindler and Mobley — the people whose protocol this is —
has as a literal checklist line: *"Without removing crystallographic waters and
ions, solvate the complex or embed it in a membrane."* **[FT]** Schindler et al.
2020 (Merck benchmark): *"all crystal waters were retained."* **[FT, chemRxiv
preprint; the published JCIM wording unverified]** Ross et al. 2023 and the
OpenFE 2026 assessment both retain all, the latter issuing it as a rule to
outside contributors.

**Gapsys et al. 2020 — the paper this project follows — is silent in print and
case-by-case in practice.** Its Methods say only that boxes were solvated with
TIP3P. But the `protLig_benchmark` README in the pmx repo says `protein_amber/`
holds *"co-crystallized waters and ions"* **if available**, and the deposited
files carry 345 (pde2), 318 (bace_hunt), 221 (ptp1b) … down to 5 (p38), with
**four systems — cdk2, cmet, jnk1, tyk2 — shipping no water file at all**.
So 9 of 13 retained, 4 retained none, and "we followed Gapsys et al." does not
settle anything. **[FT]**

#### Behera et al. 2025 — same group, same engine, and it measured our question

**J Chem Inf Model 2025;65(13):6927–6938, [doi:10.1021/acs.jcim.5c00947](https://doi.org/10.1021/acs.jcim.5c00947),
PMC12264970.** Behera, Hahn, Wilson, Marsili, Tresadern, Gapsys, de Groot —
GROMACS + pmx non-equilibrium, 23 targets, 80 activity-cliff pairs, 3 replicas.
Full text read here; every number below is verbatim from it. **[FT]**

> *"To assess the impact of crystal waters on RBFE accuracy, we repeated the
> entire free energy calculation protocol after removing all crystal water
> molecules… Removing the crystal waters from the 'Best set' leads to a
> significant increase in the AUE from **1.29 ± 0.12 to 1.75 ± 0.13 kcal/mol**
> (n = 80)."* — i.e. *"removal of crystal water reduces the accuracy by ~0.5
> kcal/mol."*

And the number that speaks directly to our own measurement:

> *"Using the default scaling factor of 0.57 for van der Waals radii during
> water placement, **`gmx solvate` accurately predicted only 29 ± 16% of crystal
> water positions in the binding site**"* (1 Å cutoff). Reducing the scaling
> factor *"plateaued at 42 ± 13%"*. After 5 ns of equilibration it rises to
> *"up to ~60%"*, against *"the ~80% retention rate of crystal waters"*.

They also report that after resolution, **n_Wat — waters within 5 Å of the
ligand — is the structural feature with the largest impact on AUE**, and
recommend by name: *"incorporate the SOLVATE hydration tool into the workflow,
particularly when water molecules are absent."* SOLVATE/WarPP/WaterDock predict
60–75% of positions against `gmx solvate`'s 29%, and *"a brief equilibration
period had minimal impact on these water position predictions."* On the
low-n_Wat subset SOLVATE moves AUE from 1.94 ± 0.15 to 1.54 ± 0.16 (n = 68) —
and, importantly for us, *"slightly better accuracy observed without crystal
water."*

**This gives rule 0 a fourth option that was not on the list: place the waters
with a tool built for it rather than with `gmx solvate` or by hand.** It is the
option the reference group recommends, and it does not need a crystal complex we
do not have.

#### 6 ns of plain MD will not fill a buried site — measured, not argued

Ge, Wych, Samways, Wall, Essex & Mobley, **J Chem Theory Comput
2022;18(3):1359–1381, [doi:10.1021/acs.jctc.1c00590](https://doi.org/10.1021/acs.jctc.1c00590),
PMC9241631** **[FT]**. Ten systems, all crystal waters stripped, then MD, BLUES
and GCMC tested on whether they come back. Plain MD: **60% (6/10)** — with
**70 ns blocks extended to 700 ns**. HSP90 with one ligand: *"unbiased MD cannot
rehydrate any of the three sites even with much longer simulation times
(700 ns)."* HSP90 2XJG: the one successful MD run needed **145.5 million force
evaluations** (~290 ns) against grand's 0.7 million.

And the finding that kills structure-based triage: *"inspection of experimental
crystal structures provides **no clear indication** as to which buried waters in
the binding sites will be difficult to rehydrate in simulations."* The reason no
paper gives a B-factor or occupancy cutoff is also theirs: *"crystallographic
water molecules are typically deposited at 100% occupancy even when density is
relatively weak"*; *"water occupancies are typically not refined in order to
avoid overfitting."*

**Our C1 measurement is this failure mode exactly.** One entry at 0.2 ns in four
6-ns trajectories, zero exits, occupancy then frozen for the rest of the run —
that is a site whose exchange time is longer than the simulation, and 5/12
occupancy sits inside the 29–60% band Behera measured for `gmx solvate`.
Per Otting, Liepinsh & Wüthrich, *Science* 1991;254:974–980
([doi:10.1126/science.1948083](https://doi.org/10.1126/science.1948083)),
interior-water residence times run **10⁻² to 10⁻⁸ s** while ordered *surface*
waters turn over sub-nanosecond — so **enclosure, not crystallographic order, is
the discriminator**, and C1 at 0% SASA is the interior case. **[FT via PMC]**

#### But naive restoration is not safe either

Ben-Shalom et al., **JCTC 2020;16(12):7883–7894,
[doi:10.1021/acs.jctc.0c00785](https://doi.org/10.1021/acs.jctc.0c00785)**,
ran 9 edges with crystal waters retained (method 4) and removed (method 3) under
pure MD. **[FT]** Retaining them did not improve accuracy — *"neither appears to
be significantly more accurate than the other"* — but raised mean hysteresis
**7-fold, 0.51 → 3.71 kcal/mol**, because *"method 4 places different
crystallographic waters for the two ligands, so the forward perturbation
provides rather different results from the backward one."* Per-edge |M4 − M3|
reaches **17.4 kcal/mol**.

Their warning belongs in our QC design too: *"low hysteresis does not imply good
agreement with experiment… the W1–W2 perturbation with method 3 has zero
hysteresis but deviates from the experimental value by 6.7 kcal/mol"* — both end
states were dry, so there was nothing to be inconsistent about.

**The condition this sets for option 1 is the whole decision: one water set,
placed identically in both end states of every edge.** Per-ligand restoration
from different PDB entries is Ben-Shalom's method 4.

#### Blind-challenge precedent: there is none

Across SAMPL4–9, D3R GC2015–GC4, CELPP and CSAR, **no instruction document tells
participants whether to add, restore or strip waters, and none requires
reporting it.** D3R: *"nor did we provide a 'prepared' receptor (e.g., with
hydrogens or with information about specific water molecules)."* **[FT]** CSAR
2010 explicitly invites it: waters *"included in a .pdb formatted file for
others to add back in if they so choose."* **[2°]**

Two retrospectives found water treatment decided the outcome, both unplanned.
D3R GC2015 HSP90: *"predictions for ligand HSP90_175 that used a closed
conformation and included the water molecule had the best results."* **[FT]**
SAMPL7 PHIP2 is the closer cautionary tale: *"SID 75, kept all structural waters
in their protocol, which made impossible the correct prediction of
water-displacing fragments such as F584."* **[FT]**

#### The conserved/displaced distinction: real, but assembled rather than stated

No paper says "conserved waters cancel" and backs it with a number — do not cite
that. What the literature does support is the gap between two bodies of numbers:

| regime | source | magnitude |
|---|---|---|
| strip all waters, generic congeneric edges | Behera 2025, n=80, our stack | **~0.5 kcal/mol AUE** |
| edges where one ligand displaces a buried water | Michel 2009 (3 edges), Ben-Shalom 2020 (9) | **2–20 kcal/mol, sign inversions, 7× hysteresis** |

An order of magnitude or more, and the mechanism is Michel's: the error from
trapping equals the binding free energy of the water that should have left
(5.5, 4.2, 6.9 kcal/mol for his three). A water that stays put in both end
states contributes nothing to that.

#### Unclosed gaps, kept here rather than smoothed over

Wang et al. 2015 (FEP+ benchmark) water treatment: **unknown**, paywalled —
which also leaves Gapsys 2020's inherited setup partly unexplained. Ross et al.
2020 JCTC's own with/without-GCMC RMSE table: not obtained. Wahl & Smieško 2019
per-edge values: second-hand only. JAWS's pre-FEP rule: second-hand. And **the
DENV-2 protease was deliberately out of scope for this search** — §§1–4 of this
file are our own measurement on it, not literature.

*Article metadata and the full texts of Behera et al. 2025 and Ge et al. 2022
were retrieved from PubMed/PMC.*
