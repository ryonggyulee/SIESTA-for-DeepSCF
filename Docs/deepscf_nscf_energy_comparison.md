# DeepSCF 예측 밀도로 계산한 세 가지 NSCF 총에너지

동일한 원자 배치와 예측 원자가 밀도 `In.RHO`에서 Hamiltonian을 한 번 대각화했을 때, 총에너지는 각 항에 어느 전자 상태를 쓰는지에 따라 달라진다. 여기서는 SIESTA-for-DeepSCF `ccba379`에서 `MaxSCFIterations 0`으로 얻는 세 값을 비교한다. 대상은 외부장과 DFT+U가 없는 비자성 분자의 기본 pseudopotential Kohn–Sham(KS) 내부에너지이며 이온–이온 반발을 포함한다. 300 K는 궤도의 점유수를 정하는 전자 온도다. 아래 표에서 비교하는 출력은 엔트로피 항을 뺀 `FreeEng`가 아니라 `Total` 또는 `Etot_bs`다. 현재 코드에서는 `Harris-Foulkes.Etot T`를 켜면 보관된 로그의 `Etot_bs`에 해당하는 값이 `Etot_harris`로 출력된다.

## 한 번의 대각화에서 얻는 상태

입력 밀도를 `n = rho_in`, partial-core 밀도를 `c`라 두면, Hamiltonian의 국소 퍼텐셜은 `V_in = V_ion + v_H[n] + v_xc[n+c]`이다. `V_ion`은 국소 이온 pseudopotential이다. `H[n]`을 대각화해 얻은 궤도 `ψᵢ`, 점유수 `fᵢ`, 고유값 `εᵢ`로 출력 밀도행렬 `D_out`과 출력 원자가 밀도 `m(r) = Σᵢ fᵢ |ψᵢ(r)|²`를 구성한다. 입력으로 고정하는 것은 격자 밀도 `n`이다. 출력 궤도가 만드는 `m`은 한 번의 대각화만으로는 `n`과 같을 필요가 없다.

| 에너지 기여 | (1) 고정밀도 `Etot` | (2) Harris–Foulkes `Etot_bs` | (3) 출력 상태의 `E_KS[D_out]` |
|---|---|---|---|
| 운동 | `Tr(D_out T)` | `Tr(D_out T)` | `Tr(D_out T)` |
| 비국소 이온 | `Tr(D_out V_NL)` | `Tr(D_out V_NL)` | `Tr(D_out V_NL)` |
| 국소 이온 | `∫ n V_ion` | `∫ m V_ion` | `∫ m V_ion` |
| Hartree | `E_H[n]` | `∫ m v_H[n] − E_H[n]` | `E_H[m]` |
| 교환상관(XC) | `E_xc[n+c]` | `E_xc[n+c] + ∫ (m−n) v_xc[n+c]` | `E_xc[m+c]` |
| 이온–이온 | `E_ion–ion` | `E_ion–ion` | `E_ion–ion` |

각 열의 합이 해당 총에너지다. 적분은 실공간 전체에 대해 취한다. `E_H[n] = ½ ∫ n v_H[n]`이고, 부분 코어 보정(NLCC)이 없는 경우 `c = 0`이다. 표는 SIESTA의 중성 원자 기준항을 합쳐 연속체 표기로 쓴 것이다. [SIESTA의 에너지 분해와 변수 대응](deepscf_fixed_density.md#band-sum-energy-and-partial-core-correction)

**(1)** 은 이 fork의 고정밀도 실행 결과다. `compute_correct_EKS`는 운동·비국소 항에 출력 밀도행렬을 사용한다. 그러나 `SCF.Read.Charge.Fix .true.`이면 격자 루틴이 `In.RHO`를 다시 읽어 국소 이온·Hartree·XC 에너지에는 입력 밀도가 들어간다. [출력 밀도행렬 처리](../Src/compute_energies.F90#L249) · [입력 밀도 재사용](../Src/dhscf.F#L1136)

**(2)** 에서 band sum은 `Ebs = Σᵢ fᵢ εᵢ = Tr(D_out H[n])`이다. 따라서 그 안의 국소 퍼텐셜 기댓값은 `∫ m V_in`이다. 여기에 `−E_H[n] + Dxc_pcc + E_ion–ion`을 더하면 표의 두 번째 열이 된다. `Dxc_pcc = E_xc[n+c] − ∫ n v_xc[n+c]`에서 XC 퍼텐셜을 평가할 때는 코어 밀도를 포함하고, 빼 주는 기댓값의 가중치는 원자가 밀도 `n`이다. 이는 Harris–Foulkes 식의 부분 코어 보정이다. [Soler et al., 식 (60)](https://arxiv.org/pdf/cond-mat/0111138#page=11) · [Harris, 1985](https://doi.org/10.1103/PhysRevB.31.1770) · [Foulkes & Haydock, 1989](https://doi.org/10.1103/PhysRevB.39.12520) · [코드의 조립식](../Src/write_subs.F#L313)

**(3)** 은 같은 출력 궤도에서 표준 KS 범함수를 직접 평가한 값이다. `m`으로 Hartree·XC를 다시 계산하는 데 두 번째 대각화는 필요하지 않다. 표에서 (2)와 (3)의 국소 이온 항까지는 동일하고, (2)의 Hartree·XC 항은 (3)의 두 항을 `n` 주위에서 `m−n`에 대해 1차 전개한 식이다. 한편 (2)에서 (1)을 빼면 `∫ (m−n) V_in`이 남는다. 같은 격자 적분과 물리 항을 사용하면 자기일관 한계 `m = n`에서 세 값은 일치한다. [Soler et al., 식 (46)–(47)](https://arxiv.org/pdf/cond-mat/0111138#page=10)

## 계산 조건과 수치 검증

세 평가 모두 `SolutionMethod Diagon`, `MaxSCFIterations 0`, `SCF.Read.Charge .true.`를 사용한다. 이 fork의 0회 분기는 SCF 루프 밖에서 한 번 대각화한다. (1)과 (2)는 `SCF.Read.Charge.Fix .true.`인 **같은 실행**의 최종 `Total`과 `Etot_bs`다. (3)은 같은 입력을 사용하되 `SCF.Read.Charge.Fix .false.`, `SCF.Mix DM`, `SCF.Want.Variational.EKS .true.`로 실행한 최종 `Total`이다. [0회 분기](../Src/siesta_forces.F#L559) · [출력 상태 재평가 조건](../Src/compute_energies.F90#L124)

두 사례 모두 보간이나 재정규화 없이 보관된 원본 예측 밀도를 사용했다. 각 구조에서 같은 실행 파일·기저·pseudopotential·격자로 별도 SCF 기준값을 수렴시켰다. 공통 조건은 PBE, DZP, 80 × 80 × 80 격자, Γ점, 300 K 점유수다. 상대 L1 밀도 오차는 격자에서 `Σ|rho_in − rho_SCF| / Σ|rho_SCF|`로 계산했다. 에너지 오차는 **평가값 − 수렴 SCF 값**이며, 분자 하나 기준이다.

| 실제 예측 사례 | 밀도 오차 (상대 L1) | SCF (eV) | (1) 오차 (meV) | (2) 오차 (meV) | (3) 오차 (meV) |
|---|---:|---:|---:|---:|---:|
| DeepSCF `0005` · C₄H₈ | 1.21% | −776.602813 | −1182.496 | +4.831 | +10.556 |
| `1.Testset/0001` · C₇H₈O | 1.86% | −1720.351424 | −567.883 | −51.631 | +74.168 |

두 사례에서 (2)의 절대오차가 가장 작았지만, 오차의 부호는 서로 달랐다. `0005`의 예측 파일은 셀 헤더와 SCF 셀의 벡터 성분이 최대 1.42 × 10⁻⁵ bohr 차이 난다. 표에는 그 헤더를 유지한 실행에서 프로그램이 직접 출력한 `Etot_bs`를 사용했다. 각 행의 FDF, 실행 로그와 에너지 CSV는 로컬 테스트 트리의 `Tests/DeepSCF/diagnostic/0005_original_density_ccba379/`와 `Tests/DeepSCF/diagnostic/0001_testset_original_density_ccba379/`에 있다.
