# 논문 IV: 핵심 문장, 주장, 그림, 용어 (원고 v1, 2026-12-30)

원고는 `main.tex`(PRE Regular Article, REVTeX 4.2), 그림은 `figures/make_figures.py`, 표의 숫자 대조는 `check_numbers.py`, 참고문헌 대조는 `reference_check.md`.

**핵심 문장.** 한 핵에서 자란 육각 무늬는 다른 방위의 결정립이 생기지 않아서가 아니라 줄어들어 사라져서 단결정이 된다. 무늬의 가장자리가 먼저 원반 끝에 닿으면 다결정으로 남으므로 문턱 반지름이 있고, 약한 비선형에서는 상관 길이의 13–16배다. 고리 밖의 파동은 격자가 다른 방위를 억누르는 감쇠 |σ|를 약하게 하고, 문턱은 $\sqrt{|\sigma|}$를 따라 줄어든다.

## 주장

| | 주장 | 등급 | 어디 | 튼튼함 |
|---|---|---|---|---|
| C1 | 판정은 핵생성 뒤의 원반 반지름이 정한다 | 수치확인 | IV A, 그림 2 | 짝 비교 36:0, 33:0. ε₀=0.2, g₂=1만 |
| C2 | 다른 방위의 결정립은 생겼다가 작은 원반에서 줄어 사라진다 | 수치확인(두 방정식) | IV B, 그림 1, 3 | g₂=0.5, 2.6a에서 48개 중 48개가 거치고 47개가 고쳐짐 |
| C3 | 문턱은 ξ의 상수배여야 한다 | 척도 논증 | IV B, 식 (11) | 상수는 2배쯤 크다 |
| C4 | κ→0에서 $R\sqrt{\varepsilon_0}=aF(e)$ | 눈금 바꿈은 유도, 도달은 수치확인 | II C, IV C, 그림 4 | e=0.2에서 직접, 0.4는 외삽 |
| C5 | 고리 밖의 파동은 κ로만 들어오고 감쇠를 약하게 한다 | 유도(3차) + 선형화 | IV D, 부록 A, 그림 5(a) | 결합 계수는 수치로 대조 |
| C6 | $R_{1/2}\simeq 3.05\,a\sqrt{\lvert\sigma\rvert}/\varepsilon_0$ (κ≤1) | 수치확인, **유도 아님** | IV D, 그림 5(b) | 아홉 점 8%, 따로 한 일곱 조건 0.86–1.25. κ>1에서 틀림 |
| C7 | 움직이는 문턱의 속도는 램프 속도에 거의 무관하다 | C6에서 예측 + 수치확인 | V B, 그림 6(b) | 구간 ±25%, 크기는 2배 어긋남 |
| C8 | 바깥의 ε가 중심의 1/10이면 크기 제한을 피한다 | 수치확인 | V A, 그림 6(a) | ε₀=0.2, g₂=1만 |

## 넣지 않은 것

- 시간차 규칙 Λ(5.49), 두 방위 모형의 $\ln(1/\rho)$ 식(5.55): 자료와 어긋남.
- 기각한 설명(선형 파동과의 경주, 프레넬, 회절, 파수 선택): 본문은 "바깥 파동은 원인이 아니다"만 말한다.
- 다시 계산하지 않은 512² 자료(5.19, 5.22, 5.26, 5.31, 5.39 일부, 5.46 (5))와 균일 램프의 결함 밀도.

## 용어 (쓸 이름 / 버린 이름)

foreign grain / other, transient grain · spot / seed · nucleus(최대 진폭 0.3g₂ 뒤) · critical ring, off-ring waves / circle, side waves, harmonics(격자의 배음만) · ring-only equation · substituted equation / one-parameter theory · two-lattice (amplitude) equations / two orientations · half radius $R_{1/2}$ · moving onset / ramp front

## 기호

$\varepsilon_0,R$ 식 (2) · $g_2$ 식 (1) · $a$ II A · $A_0$ 식 (5) · $\xi=2/\sqrt{\varepsilon_0}$ II B · $e$ 식 (6) · $F$ 식 (7) · $\kappa$ 식 (8) · $\Psi_6$, $R_{1/2}$ III · $w$ III(고리의 창; 표 V에서는 핵의 폭) · $\rho,\delta$ IV B · $\alpha,\beta,c$ IV B · $\Gamma,\sigma,\hat A$ 식 (13), (14) · $\ell,C$ 식 (15) · $\mu,v,\varepsilon_{\rm j}$ V B

## 투고 전에 저자가 정하거나 확인할 것

1. 제목, 학술지(PRE), 공저자, 연구비 문장이 이 연구에 맞는지.
2. AI 사용 문장: APS는 도구 이름과 판, 쓰임, 저자가 어떻게 이끌고 확인했는지를 적도록 한다. 원고는 "Claude Opus 5.6"만 적었다. 앞선 계산에 다른 판을 썼으면 고친다.
3. `reference_check.md`에서 "제목·일반 지식"인 문헌의 내용.
4. 저장소 릴리스와 Zenodo DOI (지금은 GitHub 주소만 인용).
5. 가까운 새 글: Xie, *A Critical Nucleus and a Local Nucleation Threshold for Localized Hexagonal Patterns in the Planar Swift–Hohenberg Equation* (2026, 10.21203/rs.3.rs-11948521/v1). 제목만 보았고 원문을 열지 못해 인용하지 않았다.

## 심사 전에 하면 좋은 계산

1. 결정립계의 에너지와 이동도를 κ의 함수로 재기: C6의 유도와 κ>1에서 틀리는 까닭.
2. 원반 모양을 바꿔 C6의 상수가 얼마나 변하는지(온전한 식에서).
3. 약한 바깥을 다른 (ε₀, g₂)에서 한 번 더.
