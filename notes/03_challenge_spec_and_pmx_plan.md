# Alchemistry 2027 — 공식 제출 규격 및 RTX 4090 `GROMACS + pmx` 실행 계획

## 1. 공식 챌린지 규격 요약 (`openadmet/alchemistry-2027-challenge`)

- **표적 및 데이터**: Dengue-2 (DENV-2) NS2B-NS3 프로테아제, 최종 테스트셋 **50개 화합물** (2026-12-07 리스코어 시 Tris pH 8.5 측정 4종 `A_003, A_011, A_013, A_024` 제외 → **50개 전원 HEPES pH 7.5 단일 FRET 프로토콜**).
- **결정구조 배경**: Apo 결정(30% PEG6000, 0.01 M $\text{ZnCl}_2$, 0.1 M Tris pH 7.5, 10% ethylene glycol)에 `A_027` 10 mM soaking, 해상도 2.6 Å.
- **일정 (UTC 23:59 기준)**:
  - 중간 리더보드 마감: **2027-01-15** (공개 2027-01-25)
  - 최종 마감: **2027-03-25** (최종 발표 2027-04-01~)
- **평가 지표 & 제한**:
  - 주 순위 지표: **Kendall's $\tau$** (보조: Spearman's $\rho$, Pearson $R^2$; Relative 제출은 라이브 보드에서 `ST-RAE`/`MAE` `N/A`, 최종 분석 시 mean-centering).
  - 라이브 리더보드는 **24/50 서브셋** 채점, 중간/최종 보드는 **50개 전체** 채점.
  - 제출 쿨다운 **48시간**, 팀당 단일 HF 계정, 최종 리더보드 등재 전 `Method Report Link` (`https://...`) 필수.

### 제출 파일 스키마 (모든 수치 단위: **kcal/mol**)
1. **화합물별 예측 CSV/Parquet (필수, 정확히 50행, NaN/inf 금지)**:
   ```csv
   Molecule_Name,CXSMILES (CDD Compatible),denv2_ns2b_ns3_potency_predicted,denv2_ns2b_ns3_potency_predicted_uncertainty
   ```
2. **Perturbation Network CSV (Relative 방식 필수)**:
   ```csv
   Molecule_Name_A,Molecule_Name_B,denv2_ns2b_ns3_potency_predicted_ddg,denv2_ns2b_ns3_potency_predicted_ddg_uncertainty
   ```
   - 50개 노드 연결 그래프 권장 (disconnected component / 중복 / 자기루프 자동 점검).
3. **예측 포즈 `.zip` (선택, 미채점)**: 준비·양성자화된 복합체 `.pdb`/`.cif` 50개.
4. **Method Disclosure 필수 필드 (Relative)**: `pose_prediction`, `protonation`, `protein_prep`, `forcefields`, `alchemical_engine`, `topology`, `sampling` (+ 선택: `charge_handling`, `network_design`, `compute`, `nonstandard`).

---

## 2. 핵심 리스크 및 성공 요인 체크포인트

1. **양성자화 (HEPES pH 7.5)**:
   - `+2` 유력 4종: `A_027` (기준 결정 리간드), `A_035`, `A_048`, `A_053` (라세미체)
   - 최우선 `+1` vs `+2` 경계선: `A_052` (`-CH2CH2F`)
   - `+1` 유력: 플루오로에틸 5종 (`A_005, A_029, A_033, A_018, A_034` — `A_005`는 6-Cl 부재로 코어 $\text{p}K_a$ 추가 확인) + 나머지 40종
2. **전하 변화 엣지 (`+1` ↔ `+2`)**: `+1` 클러스터와 `+2` 클러스터를 전하 보존 백본으로 분리 구축 후, **`pmx` co-alchemical ion** (박스 중성 유지)으로 3~4개 중복 브릿지 엣지 연결.
3. **토토머 고정**: 결정구조(`N2···B:PHE130.O = 2.41 Å`, `2-NH···B:ASP129.OD1 = 2.83 Å`) 기준 **6-Cl 인접 `N2-H` 토토머**로 50개 통일.
4. **초기 3D 바인딩 포즈**:
   - `A_027` (`data/prepared/ref_lig_A027.pdb`) 기반 MCS 구속 정렬.
   - 비대칭 방향족 치환기(`A_001/A_010, A_006/A_009, A_015, A_016, A_026, A_031, A_044, A_045` 등)는 **0°/180° 양쪽 링 플립** 비교 선별.
   - 얕은 표면 포켓 + 보라색 NS2B(`A:ASP81–SER83`) 벽면 충돌 확인 필수.
5. **라세미체 3종 (`A_022`, `A_041`, `A_053`) & 거울상 쌍 (`A_001/A_010`, `A_017/A_038`)**:
   - 라세미체는 $(R)/(S)$ 각각 계산 후 볼츠만 합성:
     $$\Delta G_{\text{rac}} = -RT \ln\left[\frac{1}{2}\left(e^{-\Delta G_R / RT} + e^{-\Delta G_S / RT}\right)\right]$$
   - 거울상 쌍은 아키랄 아제티딘 허브(`A_014`, `A_019`) 경유 연결 권장.

---

## 3. RTX 4090 데스크톱 `GROMACS + pmx` 실행 로드맵 (`fep_tutorial` 기반)

기존 `github.com/jaeohshin/fep_tutorial`의 **`tyk2` (`acpype` GAFF2/AM1-BCC)** + **`cdk8_pmx` (`pmx` 비평형 스위칭, 6 ns eq + 80×50 ps forward/reverse + Crooks/BAR)** 파이프라인을 결합해 실행합니다.

- **예상 계산 속도**: DENV-2 복합체는 **27,620 atoms**(`cdk8_pmx` 123k atoms의 ~1/4.5)이므로 RTX 4090 기준 **엣지당 ~1.5–2시간** 예상 → 전체 ~75–85 edges(사이클 폐합 포함)를 단일 GPU로 **5–7일 내 1차 완주 가능**.

### Day 2 (RTX 4090) 즉시 실행 순서
1. **환경 활성화**: `conda activate fep` (`GROMACS 2024.5/2025.4`, `pmx 4.1.3+`, `AmberTools`/`acpype`, `rdkit`, `cinnabar`).
2. **수용체 파일럿 MD 검증**:
   - `data/prepared/complex_loop_fixed_A027.pdb` (2체인, `4M9K` `28–32 KGILG` 루프 복원 완료) + `A_027` (`+2` vs `+1` 비교 테스트)로 **10–20 ns 일반 MD** 실행.
   - 체크: `A_027` RMSD (< 2.0 Å), `B:ASP129`/`B:PHE130`/`B:GLY151`/`A:ASP81` H-bond 유지, NS2B(`Chain A`) 닫힌 형태 유지, 포켓 내 물 분자 유입, `PROPKA`로 pH 7.5 기준 `B:HIS51`(`HID` vs `HIP`) 교차 확인.
3. **53개 입체이성질체 준비 & 파라미터화**:
   - 라세미체 3종 전개(53개), `N2-H` 토토머 통일, pH 7.5 양성자화 확정, `A_027` MCS 정렬 + 링 플립 선별.
   - `acpype` (GAFF2 + AM1-BCC)로 53개 리간드 토폴로지 생성.
4. **Perturbation Network & `pmx` 하이브리드 생성**:
   - `+1` / `+2` 클러스터 + 사이클 폐합 중복 엣지 + co-alchemical ion 브릿지 엣지 설계 (~75–85 edges).
   - `pmx atomMapping` → `pmx ligandHybrid` 자동화 및 링 개폐 엣지(`A_004, A_040`) 점검.
5. **본 계산 & 1차 중간 제출 (목표: 2027-01-15 이전)**:
   - 전 엣지 complex/water 레그 비평형 스위칭 실행 → `pmx analyse` (`Conv ≈ 1.0`, `wplot` 겹침 QC).
   - `kJ/mol → kcal/mol` (`/ 4.184`) 변환 → `cinnabar`/MLE로 50개 $\Delta G \pm \sigma$ 추정 + 라세미체 볼츠만 합성 → 제출 검증 후 라이브 리더보드 1차 제출.
6. **고도화 (2027-01-25 ~ 2027-03-25)**:
   - 사이클 폐합 오차 큰 엣지 재계산(포즈/링플립/스위칭 시간 연장) + **OpenFF 2.x (Sage)** 제2 역장 컨센서스 평균 검토.
