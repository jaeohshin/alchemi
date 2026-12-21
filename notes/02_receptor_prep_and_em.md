# Alchemistry 2027 — 어세이 pH 확인, 수용체 PDB 정제 및 GROMACS EM 드라이런 기록

## 1. 공식 문서 및 어세이 pH 확인 결과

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

## 2. 수용체 PDB 정제 (`scripts/02_prep_receptor_pdb.py`)

입력: `data/raw/alchemistry-2027-challenge_reference_complex.pdb`
산출물:
- `data/prepared/receptor_clean_capped.pdb` (1,446 heavy atoms, 3개 체인, 195잔기)
- `data/prepared/ref_lig_A027.pdb` (27 heavy atoms + `CONECT`)
- `data/prepared/ref_zn_removed.pdb` (1 atom, 표면 결정 Zn 백업)

### 적용한 구조 결정 근거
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

## 3. GROMACS CPU 전처리 및 EM 드라이런 결과 (`scripts/03_gmx_em_dryrun.sh`)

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

## 4. Chain B 결손 루프 (`28–32`, `KGILG`) 복원 및 EM 재검증 (`scripts/02b_graft_loop_4m9k.py`)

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

## 5. 내일 RTX 4090 데스크톱 인계 포인트

1. **시스템 크기 이점**: 전체 약 **27.6k atoms**로 매우 컴팩트하여 RTX 4090에서 빠른 샘플링이 가능합니다.
2. **이온 강도 옵션**: 드라이런은 표준 `0.15 M NaCl`로 검증했으며, 실제 어세이 버퍼(`~50 mM NaCl`)에 맞추고 싶으면 `genion -conc 0.05`로만 조정하면 됩니다.
3. **결손 루프(`28–32`) 선택지**: `LIG`에서 13.7–18.0 Å 떨어져 있으므로 검증된 `ACE`/`NME` 캡핑 구조를 그대로 쓰거나(필요 시 `GLN27`/`TYR33` Cα 약한 거리/위치 구속), 원하면 4090 환경에서 `PDBFixer`/`MODELLER`로 5잔기 루프를 채워 넣을 수 있습니다.
4. **리간드 연결 순서**:
   - `data/prepared/ref_lig_A027.pdb`를 3D 템플릿으로 53개 입체이성질체(50개 중 라세미체 3종 전개) MCS 정렬 + `N2-H` 토토머 통일.
   - `AmberTools`/`acpype`(GAFF2 + AM1-BCC) 또는 `OpenFF` 파라미터화 후, `data/prepared/receptor_clean_capped.pdb` 기반 복합체 `topol.top`에 결합.
   - `A_027, A_035, A_048, A_053` (`+2` 유력) 및 **`A_052` (pH 7.5 경계선, `+1` vs `+2`)**의 정확한 $\text{p}K_a$/마이크로종 확정 후, `+1` 그룹과 `+2` 그룹을 전하 보존 백본 + co-alchemical ion/전하 보정 엣지로 연결한 `pmx` 네트워크 구축 → 파일럿 10–20 ns MD 후 본 FEP 실행.

